/*
 * GCV-11 (provisional label) -- ECSIM linear-solver control on production ECSIM systems
 * (Phase 1b, src/pic/gyro/PHASE1B_SOLVER_DESIGN.md).  Specification: README.md in this directory; the
 * acceptance criteria there were frozen before the first run.
 *
 * What the driver does (thin adapter; no force law, deposit, field update, push or solver is duplicated)
 * -------------------------------------------------------------------------------------------------------
 *  - Builds the production periodic mesh, sets the initial fields and the quiet-start particles of one of two
 *    fixtures and advances the system ONLY through PIC::TimeStep() (ECSIM::TimeStep -> Solver->Solve(...)):
 *      fixture 'uniform' (GCV-05 style): uniform oblique B0, E = 0, uniform particle states (GC or full-orbit
 *                        electrons, full-orbit ions) on a regular sub-lattice in every cell;
 *      fixture 'mode'    (GCV-06 style): B0 || z plus one transverse Fourier mode exp(i k (z - zmin)) in E, B
 *                        and the full-orbit velocities (amplitudes from the parameter file).
 *  - Sets the pre-Phase-1b solver controls PIC::CPLR::FLUID::EFieldTol / EFieldIter (as every existing ECSIM
 *    test driver does) and, for an 'explicit' configuration only, the Phase-1b LinearSolverSettings (once,
 *    before the first step; gcv11_solver_api.h).  A 'default' configuration touches no Phase-1b setting.
 *  - After every PIC::TimeStep() it READS (never writes):
 *      the stored matrix rows of ECSIM::Solver (MatrixRowTable: Elements[].node/CornerNodeID,
 *      ElementDataTable[].iVar/MatrixElementValue), the stored RHS (row->Rhs), the stored final solution
 *      (gcv11_solver_api.h StoredSolution), the corner fields E^n (snapshot before the step), E^{n+theta}
 *      (OffsetE_HalfTimeStep), E^{n+1} (CurrentEOffset), the centre B and the particles, and the Phase-1b
 *      LinearSolverReport (PHASE1B builds; the rep_status/rep_tol/rep_rho_first/rep_ncap/rep_min_rcond fields
 *      are information only).
 *    and computes with its OWN arithmetic (own loops over the stored entries; the production MultiplyVector,
 *    exchange buffers and unknown-vector indexing are not used):
 *      (i)   the true relative residual rho = ||b - A x||_2/||b||_2 in long double, the rounding bound of a
 *            float64 evaluation, and the unpack consistency E_conv (E^{n+theta} - E^n) = x;
 *      (iii) at the declared steps, a rigorous upper bound U = sqrt(||A||_1 ||A||_inf) of ||A||_2, a power
 *            estimate of sigma_max(A) and Lanczos estimates of the extreme eigenvalues of sym(A) (refutation
 *            test of sym(A) >= I, i.e. ||A^-1|| <= 1);
 *      (iv)  FNV-1a 64-bit hashes of A, b, x, E^n, E^{n+theta}, E^{n+1}, B and the particle state in a canonical
 *            (global-index / sorted) order, plus binary dumps at the declared steps.
 *  - Columns of the stored rows are mapped to the global periodic corner lattice from the GEOMETRY of the
 *    element's block (node->xmin + local corner index * h); the local corner index is decoded from
 *    CornerNodeID with a table built from getCornerNodeLocalNumber().  The mapping is checked: every column
 *    must be one of the 27 periodic neighbours of the row's corner and every (row, column) pair unique.
 *
 * Outputs (rank 0): gcv11_manifest.txt, gcv11_solver.dat (one 'GCV11_SOLVE' line per step, key=value),
 * gcv11_dump_nNNNN.bin (+ gcv11_dump_layout.txt), gcv11_skipped.txt (only if the configuration needs an API
 * this build does not have).  stdout carries 'GCV11_STEP_BEGIN n' / 'GCV11_STEP_END n' markers (flushed).
 *
 * Units: those of the build (NORM: normalized; SI: m, s, T, V/m).  The linear-system unknown is the Gaussian
 * x = E_conv (E^{n+theta} - E^n) (src/pic/ecsim/README.md section 1).  Frame: Cartesian frame of the box.
 * Time: record n is the solve of step n (transition n-1 -> n), read after the n-th PIC::TimeStep().
 * Determinism: no random numbers (rnd_seed(100) anyway); the Lanczos/power start vectors are deterministic.
 * Failure behaviour: any inconsistency of the fixture, mesh, row table or column mapping stops the run through
 * AMPS exit() with a message (the checker classifies a non-zero exit of a configuration that is not expected
 * to stop as ERROR).
 */

#include "pic.h"
#include "constants.h"

#include <cerrno>
#include <cfloat>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <complex>
#include <map>
#include <unordered_map>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <iostream>
#include <fstream>

#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "meshAMRgeneric.h"

#include "../../srcInterface/LinearSystemCornerNode.h"
#include "linear_solver_wrapper_c.h"

#include "gyro/gc_implicit_response.h"

#include "ECSIMSolverControl.dfn"
#include "gcv11_solver_api.h"

#include "Exosphere.dfn"
#include "Exosphere.h"

#if _PIC_GYROKINETIC_MODEL_MODE_ != _PIC_MODE_ON_ || _USE_MAGNETIC_MOMENT_ != _PIC_MODE_ON_ || _USE_PARTICLE_V_PARALLEL_NORM_ != _PIC_MODE_ON_
#error "GCV-11: the build must enable _PIC_GYROKINETIC_MODEL_MODE_, _USE_MAGNETIC_MOMENT_ and _USE_PARTICLE_V_PARALLEL_NORM_"
#endif

#if _PIC_BC__PERIODIC_MODE_ != _PIC_BC__PERIODIC_MODE_ON_
#error "GCV-11: the fixture requires periodic boundary conditions"
#endif

//domain limits used by the periodic mesh generator (set from the parameter file before the mesh is built)
double xmin[3]={0.0,0.0,0.0};
double xmax[3]={0.0,0.0,0.0};

namespace GCV11 {

  typedef std::complex<double> cplx;
  namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;

  const double U53=std::ldexp(1.0,-53);                  //unit roundoff of float64
  const long double ULD=LDBL_EPSILON/2.0L;               //unit roundoff of long double

  //---------------------------------------------------------------------------------------------
  //declared run-time inputs (code units of the build)
  struct cParams {
    std::string case_id,unit_mode,fixture,electron_model,polarization,config,ls_settings;
    int n_steps=-1;
    double dt=-1.0;
    double xmin[3]={0,0,0},xmax[3]={0,0,0};
    int cells[3]={-1,-1,-1};
    int ppc[3]={-1,-1,-1};
    double lattice_offset_electron[3]={-1,-1,-1},lattice_offset_ion[3]={-1,-1,-1};
    double number_density=-1.0;
    double B0[3]={0,0,0};

    //fixture 'uniform'
    double v0_electron[3]={0,0,0};      //full-orbit electrons
    double v_parallel0_electron=0.0;    //GC electrons
    double mu_electron=0.0;             //GC electrons
    double v0_ion[3]={0,0,0};

    //fixture 'mode'
    double k=0.0;
    cplx icE[2],icB[2];
    std::vector<cplx> icV[2][2];        //[species 0=electron,1=ion][component x,y][z sub-lattice plane]

    //pre-Phase-1b controls (PIC::CPLR::FLUID::EFieldTol / EFieldIter), set in every configuration
    double solver_tol=-1.0;
    int solver_max_iter=-1;

    //Phase-1b settings of an 'explicit' configuration
    GCV11::SolverAPI::cSettings ls;

    //adapter controls (no influence on the production computation)
    std::vector<int> kappa_steps,dump_steps;
    int lanczos_steps=150,power_steps=100;
  } P;

  double h=0.0;                         //cubic cell size
  int iElectron=-1,iIon=-1;
  bool ElectronGC=false;
  int Nc=0;                             //real corners = real cells of the periodic box
  int Nrow=0;                           //3*Nc unknowns
  long int nExpectedParticles=0;

  void Fatal(int line,const std::string& msg) {
    exit(line,__FILE__,("GCV11: "+msg).c_str());
  }

  //---------------------------------------------------------------------------------------------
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

    auto has=[&](const std::string& key)->bool {return kv.find(key)!=kv.end();};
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
    auto ilist=[&](const std::string& key)->std::vector<int> {
      std::vector<int> r;
      auto it=kv.find(key);
      if (it==kv.end()) Fatal(__LINE__,"missing parameter "+key);
      for (auto& s : it->second) r.push_back(inum(s));
      return r;
    };

    P.case_id=get("case_id",1)[0];
    P.unit_mode=get("unit_mode",1)[0];
    P.fixture=get("fixture",1)[0];
    P.electron_model=get("electron_model",1)[0];
    P.polarization=get("polarization",1)[0];
    P.config=get("config",1)[0];
    P.n_steps=inum(get("n_steps",1)[0]);
    P.dt=num(get("dt",1)[0]);
    P.number_density=num(get("number_density",1)[0]);
    P.solver_tol=num(get("solver_tol",1)[0]);
    P.solver_max_iter=inum(get("solver_max_iter",1)[0]);
    P.ls_settings=get("ls_settings",1)[0];
    P.kappa_steps=ilist("kappa_steps");
    P.dump_steps=ilist("dump_steps");
    P.lanczos_steps=inum(get("lanczos_steps",1)[0]);
    P.power_steps=inum(get("power_steps",1)[0]);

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
      if (P.ppc[d]<1) Fatal(__LINE__,"ppc must be >= 1");
    }

    if (P.electron_model!="GC" && P.electron_model!="FO") Fatal(__LINE__,"electron_model must be GC or FO");
    if (P.polarization!="on" && P.polarization!="off") Fatal(__LINE__,"polarization must be on or off");
    if (P.ls_settings!="default" && P.ls_settings!="explicit") Fatal(__LINE__,"ls_settings must be default or explicit");

    if (P.fixture=="uniform") {
      if (P.electron_model=="GC") {
        P.v_parallel0_electron=num(get("v_parallel0_electron",1)[0]);
        P.mu_electron=num(get("mu_electron",1)[0]);
        if (!(P.mu_electron>=0.0)) Fatal(__LINE__,"mu_electron must be >= 0");
      }
      else {
        for (int d=0;d<3;d++) P.v0_electron[d]=num(get("v0_electron",3)[d]);
      }
      for (int d=0;d<3;d++) P.v0_ion[d]=num(get("v0_ion",3)[d]);
    }
    else if (P.fixture=="mode") {
      P.k=num(get("wave_number",1)[0]);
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
      if (P.B0[0]!=0.0 || P.B0[1]!=0.0 || !(P.B0[2]>0.0)) Fatal(__LINE__,"fixture mode: B0 must be along +z");
      if (!(P.k>0.0)) Fatal(__LINE__,"fixture mode: wave_number must be > 0");
    }
    else Fatal(__LINE__,"fixture must be uniform or mode");

    if (P.ls_settings=="explicit") {
      P.ls.Tol=num(get("ls_tol",1)[0]);
      P.ls.MaxIterPerCall=inum(get("ls_max_iter_per_call",1)[0]);
      P.ls.MaxRestarts=inum(get("ls_max_restarts",1)[0]);
      P.ls.Preconditioner=get("ls_preconditioner",1)[0];
      P.ls.ResidualPolicy=get("ls_residual_policy",1)[0];
      //one control, one value: the pre-Phase-1b controls carry the same tolerance and iteration limit
      if (P.ls.Tol!=P.solver_tol || P.ls.MaxIterPerCall!=P.solver_max_iter)
        Fatal(__LINE__,"explicit configuration: ls_tol/ls_max_iter_per_call must equal solver_tol/solver_max_iter");
      if (!(P.ls.Tol>0.0) || P.ls.MaxIterPerCall<1 || P.ls.MaxRestarts<0) Fatal(__LINE__,"invalid ls_* values");
    }
    else {
      for (const char* k : {"ls_tol","ls_max_iter_per_call","ls_max_restarts","ls_preconditioner","ls_residual_policy"})
        if (has(k)) Fatal(__LINE__,std::string("default configuration must not set ")+k);
    }

    if (P.n_steps<1 || !(P.dt>0.0) || !(P.number_density>0.0) || !(P.solver_tol>0.0) || P.solver_max_iter<1 ||
        P.lanczos_steps<2 || P.power_steps<1) Fatal(__LINE__,"invalid parameter values");

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    if (P.unit_mode!="NORM") Fatal(__LINE__,"executable built with _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ but the parameter file declares "+P.unit_mode);
#elif _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
    if (P.unit_mode!="SI") Fatal(__LINE__,"executable built with _PIC_FIELD_SOLVER_INPUT_UNIT_SI_ but the parameter file declares "+P.unit_mode);
#else
#error "GCV11: unknown _PIC_FIELD_SOLVER_INPUT_UNIT_"
#endif

    //cubic cells; 2 real blocks per direction of the periodic mesh generator
    h=(P.xmax[2]-P.xmin[2])/P.cells[2];
    const int bc[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    for (int d=0;d<3;d++) {
      double hd=(P.xmax[d]-P.xmin[d])/P.cells[d];
      if (fabs(hd-h)>1.0e-12*h) Fatal(__LINE__,"the cells must be cubic");
      if (P.cells[d]!=2*bc[d]) Fatal(__LINE__,"cells per direction must be 2*BlockCells");
    }

    if (P.fixture=="mode") {
      double m=P.k*(P.xmax[2]-P.xmin[2])/(2.0*Pi);
      if (fabs(m-floor(m+0.5))>1.0e-9) Fatal(__LINE__,"wave_number is not a Fourier mode of the box");
    }

    Nc=P.cells[0]*P.cells[1]*P.cells[2];
    Nrow=3*Nc;
  }

  //---------------------------------------------------------------------------------------------
  bool IsPeriodicGhostBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    for (int iface=0;iface<6;iface++) if (node->GetNeibFace(iface,0,0,PIC::Mesh::mesh)==NULL) return true;
    return false;
  }

  double LocalResolution(double *x) {return 1.05*sqrt(3.0)*h;}
  double LocalTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {return P.dt;}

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
  //global periodic lattice index of a point that lies on the corner lattice (positions in code units)
  inline int WrapIndex(double x,int d) {
    long int t=lround((x-P.xmin[d])/h);
    return (int)(((t%P.cells[d])+P.cells[d])%P.cells[d]);
  }

  inline int CornerGlobal(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,int i,int j,int k) {
    const int ind[3]={i,j,k};
    int g[3];
    for (int d=0;d<3;d++) g[d]=WrapIndex(node->xmin[d]+ind[d]*h,d);
    return g[0]+P.cells[0]*(g[1]+P.cells[1]*g[2]);
  }

  //global index of the cell (i,j,k) of a real block (centre node)
  inline int CellGlobal(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,int i,int j,int k) {
    const int ind[3]={i,j,k};
    int g[3];
    for (int d=0;d<3;d++) {
      long int t=(long int)floor((node->xmin[d]+(ind[d]+0.5)*h-P.xmin[d])/h);
      g[d]=(int)(((t%P.cells[d])+P.cells[d])%P.cells[d]);
    }
    return g[0]+P.cells[0]*(g[1]+P.cells[1]*g[2]);
  }

  inline void CornerCoords(int g,int *c) {
    c[0]=g%P.cells[0];
    c[1]=(g/P.cells[0])%P.cells[1];
    c[2]=g/(P.cells[0]*P.cells[1]);
  }

  //---------------------------------------------------------------------------------------------
  //single Fourier mode: Re(a exp(i k (z - zmin)))
  inline double Mode(const cplx& a,double z) {
    return std::real(a*std::exp(cplx(0.0,P.k*(z-P.xmin[2]))));
  }

  //initial fields on every allocated node of the local blocks (ghost cells and periodic ghost blocks included:
  //the uniform state and the z mode are periodic, each image takes its own value); UpdateData() afterwards
  void SetIC() {
    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;
      const double dz=(node->xmax[2]-node->xmin[2])/_BLOCK_CELLS_Z_;

      for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) continue;

        double E[3]={0.0,0.0,0.0};
        if (P.fixture=="mode") {
          const double z=node->xmin[2]+k*dz;
          E[0]=Mode(P.icE[0],z),E[1]=Mode(P.icE[1],z);
        }

        char *offset=CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        for (int d=0;d<3;d++) {
          ((double*)(offset+ECSIM::CurrentEOffset))[d]=E[d];
          ((double*)(offset+ECSIM::OffsetE_HalfTimeStep))[d]=E[d];
        }
      }

      for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        if (CenterNode==NULL) continue;

        double B[3]={P.B0[0],P.B0[1],P.B0[2]};
        if (P.fixture=="mode") {
          const double z=node->xmin[2]+(k+0.5)*dz;
          B[0]+=Mode(P.icB[0],z),B[1]+=Mode(P.icB[1],z);
        }

        char *offset=CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        double *Bc=(double*)(offset+ECSIM::CurrentBOffset),*Bp=(double*)(offset+ECSIM::PrevBOffset);
        Bc[ECSIM::BxOffsetIndex]=B[0],Bc[ECSIM::ByOffsetIndex]=B[1],Bc[ECSIM::BzOffsetIndex]=B[2];
        Bp[ECSIM::BxOffsetIndex]=B[0],Bp[ECSIM::ByOffsetIndex]=B[1],Bp[ECSIM::BzOffsetIndex]=B[2];
      }
    }

    PIC::BC::ExternalBoundary::UpdateData();
  }

  //code-unit mass of a species (mover/deposit convention, PHASE1_DESIGN.md section 6)
  double CodeMass(int spec) {
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    return picunits::si2no_m(PIC::MolecularData::GetMass(spec),PIC::Units::Factors);
#else
    return PIC::MolecularData::GetMass(spec);
#endif
  }

  //quiet start: in every cell of every real block ppc_x*ppc_y*ppc_z markers per species at
  //x_d = x_cell_min_d + h (i_d + f_d)/ppc_d.
  //  uniform: GC electrons V = v_par0 b, v_par = v_par0, mu, v_drift = 0, v_normal = sqrt(2 mu |B0|/m);
  //           FO electrons v = v0_electron; ions v = v0_ion.
  //  mode:    FO species v = Re(u_c exp(i k (z_p - zmin))) (x,y), v_z = 0; GC electrons v = v_par = mu = 0.
  //Weight w = n h^3/(ppc_x ppc_y ppc_z) (global per species).
  long int PrepopulateDomain() {
    namespace PB=PIC::ParticleBuffer;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    long int nLocal=0,nGlobal=0;
    double absB0=sqrt(P.B0[0]*P.B0[0]+P.B0[1]*P.B0[1]+P.B0[2]*P.B0[2]),b0[3];
    for (int d=0;d<3;d++) b0[d]=P.B0[d]/absB0;
    const double vperp=(ElectronGC && P.fixture=="uniform") ? sqrt(2.0*P.mu_electron*absB0/CodeMass(iElectron)) : 0.0;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int kc=0;kc<nCell[2];kc++) for (int jc=0;jc<nCell[1];jc++) for (int ic=0;ic<nCell[0];ic++) {
        const int ind[3]={ic,jc,kc};

        for (int s=0;s<2;s++) {
          int spec=(s==0) ? iElectron : iIon;
          const bool gc=(s==0) && ElectronGC;
          const double *f=(s==0) ? P.lattice_offset_electron : P.lattice_offset_ion;

          for (int c=0;c<P.ppc[2];c++) for (int b=0;b<P.ppc[1];b++) for (int a=0;a<P.ppc[0];a++) {
            const int sub[3]={a,b,c};
            double x[3],v[3]={0.0,0.0,0.0};

            for (int d=0;d<3;d++) x[d]=node->xmin[d]+h*(ind[d]+(sub[d]+f[d])/P.ppc[d]);

            if (P.fixture=="uniform") {
              for (int d=0;d<3;d++) v[d]=(s==1) ? P.v0_ion[d] : (gc ? P.v_parallel0_electron*b0[d] : P.v0_electron[d]);
            }
            else if (!gc) {
              v[0]=Mode(P.icV[s][0][c],x[2]);
              v[1]=Mode(P.icV[s][1][c],x[2]);
            }

            long int ptr=PB::InitiateParticle(x,v,NULL,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);

            if (gc) {
              PB::byte *pd=PB::GetParticleDataPointer(ptr);
              double vdrift[3]={0.0,0.0,0.0};
              const double vpar=(P.fixture=="uniform") ? P.v_parallel0_electron : 0.0;
              const double mu=(P.fixture=="uniform") ? P.mu_electron : 0.0;

              PB::SetVParallel(vpar,pd);
              PB::SetVNormal(vperp,pd);
              PB::SetMagneticMoment(mu,pd);
              PIC::GYROKINETIC::SetV_drift(vdrift,pd);
              if (PB::GetVParallel(pd)!=vpar || PB::GetMagneticMoment(pd)!=mu) Fatal(__LINE__,"GC marker state read-back mismatch");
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
  //FNV-1a 64-bit hash of a byte sequence (identity check of canonical arrays; not cryptographic)
  struct cFNV {
    uint64_t h=1469598103934665603ULL;
    void add(const void *p,size_t n) {
      const unsigned char *c=(const unsigned char*)p;
      for (size_t i=0;i<n;i++) {h^=c[i]; h*=1099511628211ULL;}
    }
    void addd(double v) {add(&v,sizeof(double));}
    void addi(int64_t v) {add(&v,sizeof(int64_t));}
  };

  uint64_t HashDoubles(const std::vector<double>& v) {
    cFNV f;
    if (!v.empty()) f.add(v.data(),v.size()*sizeof(double));
    return f.h;
  }

  //gather (index, nval values) records from all ranks into a global array of n*nval values; every index once
  void GatherIndexed(const std::vector<int>& idx,const std::vector<double>& val,int nval,int n,std::vector<double>& out,const char *what) {
    std::vector<double> loc;
    loc.reserve(idx.size()*(1+nval));
    for (size_t l=0;l<idx.size();l++) {
      loc.push_back((double)idx[l]);
      for (int c=0;c<nval;c++) loc.push_back(val[nval*l+c]);
    }

    int nloc=(int)loc.size();
    std::vector<int> counts(PIC::nTotalThreads),displs(PIC::nTotalThreads,0);
    MPI_Allgather(&nloc,1,MPI_INT,counts.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    int ntot=0;
    for (int r=0;r<PIC::nTotalThreads;r++) displs[r]=ntot,ntot+=counts[r];
    std::vector<double> all(ntot);
    MPI_Allgatherv(loc.data(),nloc,MPI_DOUBLE,all.data(),counts.data(),displs.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);

    if (ntot!=(1+nval)*n) Fatal(__LINE__,std::string("the gathered records do not tile the lattice: ")+what);
    out.assign((size_t)nval*n,0.0);
    std::vector<int> filled(n,0);

    for (int l=0;l<ntot;l+=1+nval) {
      int g=(int)all[l];
      if (g<0 || g>=n || filled[g]++!=0) Fatal(__LINE__,std::string("non-unique global index: ")+what);
      for (int c=0;c<nval;c++) out[(size_t)nval*g+c]=all[l+1+c];
    }
  }

  //all real-corner values of the E level at byte offset EOffset, indexed by the global corner index (3 per corner)
  void GatherCornerE(int EOffset,std::vector<double>& Eg) {
    std::vector<int> idx;
    std::vector<double> val;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) Fatal(__LINE__,"missing corner node in a real block");
        double *E=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+EOffset);
        idx.push_back(CornerGlobal(node,i,j,k));
        for (int d=0;d<3;d++) val.push_back(E[d]);
      }
    }

    GatherIndexed(idx,val,3,Nc,Eg,"corner E");
  }

  //all real-cell values of the current centre B (3 per cell, x y z)
  void GatherCellB(std::vector<double>& Bg) {
    std::vector<int> idx;
    std::vector<double> val;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        if (CenterNode==NULL) Fatal(__LINE__,"missing centre node in a real block");
        double *B=(double*)(CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+ECSIM::CurrentBOffset);
        idx.push_back(CellGlobal(node,i,j,k));
        val.push_back(B[ECSIM::BxOffsetIndex]);
        val.push_back(B[ECSIM::ByOffsetIndex]);
        val.push_back(B[ECSIM::BzOffsetIndex]);
      }
    }

    GatherIndexed(idx,val,3,Nc,Bg,"centre B");
  }

  //hash of the particle state: records (spec, x, v, v_par, mu) of all particles in real blocks, sorted
  //lexicographically on rank 0 (independent of list order and rank layout); also counts and integrity
  struct cParticleSummary {uint64_t hash=0; long int n=0,nGhost=0,nNonFinite=0;};

  cParticleSummary ParticleSummary() {
    namespace PB=PIC::ParticleBuffer;
    const int NR=9;
    std::vector<double> loc;
    long int cnt[2]={0,0},cntG[2];

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread) continue;
      const bool ghost=IsPeriodicGhostBlock(node);

      for (int ic=0;ic<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;ic++) {
        for (long int ptr=node->block->FirstCellParticleTable[ic];ptr!=-1;ptr=PB::GetNext(ptr)) {
          if (ghost) {cnt[1]++; continue;}
          PB::byte *pd=PB::GetParticleDataPointer(ptr);
          double x[3],v[3];
          PB::GetX(x,pd);
          PB::GetV(v,pd);
          loc.push_back(PB::GetI(pd));
          for (int d=0;d<3;d++) loc.push_back(x[d]);
          for (int d=0;d<3;d++) loc.push_back(v[d]);
          loc.push_back(PB::GetVParallel(pd));
          loc.push_back(PB::GetMagneticMoment(pd));
          cnt[0]++;
        }
      }
    }

    MPI_Allreduce(cnt,cntG,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);

    int nloc=(int)loc.size();
    std::vector<int> counts(PIC::nTotalThreads),displs(PIC::nTotalThreads,0);
    MPI_Gather(&nloc,1,MPI_INT,counts.data(),1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
    int ntot=0;
    if (PIC::ThisThread==0) for (int r=0;r<PIC::nTotalThreads;r++) displs[r]=ntot,ntot+=counts[r];
    std::vector<double> all((PIC::ThisThread==0) ? ntot : 1);
    MPI_Gatherv(loc.data(),nloc,MPI_DOUBLE,all.data(),counts.data(),displs.data(),MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);

    cParticleSummary s;
    s.n=cntG[0],s.nGhost=cntG[1];

    if (PIC::ThisThread==0) {
      const int np=ntot/NR;
      std::vector<int> order(np);
      for (int i=0;i<np;i++) order[i]=i;
      std::sort(order.begin(),order.end(),[&](int a,int b) {
        return std::lexicographical_compare(&all[NR*a],&all[NR*a]+NR,&all[NR*b],&all[NR*b]+NR);
      });

      cFNV f;
      for (int i=0;i<np;i++) {
        const double *r=&all[NR*order[i]];
        for (int c=0;c<NR;c++) if (!std::isfinite(r[c])) s.nNonFinite++;
        f.add(r,NR*sizeof(double));
      }
      s.hash=f.h;
    }

    return s;
  }

  //---------------------------------------------------------------------------------------------
  //decoding of CornerNodeID (local corner number of a block) into the local corner indices (i,j,k)
  std::unordered_map<long int,std::array<int,3> > CornerIdTable;

  void BuildCornerIdTable() {
    CornerIdTable.clear();
    for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
      long int id=PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k);
      if (CornerIdTable.find(id)!=CornerIdTable.end()) Fatal(__LINE__,"getCornerNodeLocalNumber is not injective on the block corner range");
      CornerIdTable[id]={i,j,k};
    }
  }

  //---------------------------------------------------------------------------------------------
  //the local part of the stored linear system in the adapter's own CSR form (global row/column indices)
  struct cLocalSystem {
    std::vector<int> R;          //global row index 3*g+iVar of each local row
    std::vector<int> ptr;        //CSR row pointers
    std::vector<int> col;        //global column index 3*g'+iVar'
    std::vector<double> val;     //stored coefficient MatrixElementValue
    std::vector<double> b;       //stored RHS row->Rhs
    std::vector<double> x;       //stored final solution (SolverAPI::StoredSolution)
    std::vector<double> Eth;     //E^{n+theta} component of the row's corner (field storage, OffsetE_HalfTimeStep)
    int mMax=0,mMin=0;           //largest / smallest number of stored entries in a local row
    long int nStructBad=0;       //rows with a column outside the 27-point periodic neighbourhood of the row's corner,
                                 //a repeated column, or a local column whose production index disagrees (see below)
    long int nLocalChecked=0;    //entries whose geometric column was cross-checked against the production indexing

    //gather layout of the local rows (identical for every vector of this step)
    std::vector<int> counts,displs,Rall;
  } S;

  void BuildLocalSystem() {
    auto *solver=ECSIM::Solver;
    if (solver==NULL) Fatal(__LINE__,"ECSIM::Solver is NULL");

    //the row list (Solve() packing order) and the row table (MultiplyVector order) must be the same rows
    int nList=0;
    for (auto *row=solver->MatrixRowListFirst;row!=NULL;row=row->next) nList++;
    if (nList!=solver->MatrixRowTableLength) Fatal(__LINE__,"the row list and the row table differ in length");
    if (solver->SubdomainPartialUnknownsVector==NULL) Fatal(__LINE__,"the solver has no unknown vector (no solve yet)");

    S.R.clear(),S.ptr.assign(1,0),S.col.clear(),S.val.clear(),S.b.clear(),S.x.clear(),S.Eth.clear();
    S.mMax=0,S.mMin=1<<30,S.nStructBad=0,S.nLocalChecked=0;

    //production local unknown index (LinearSolverUnknownVectorIndex of a local row's corner) -> global corner,
    //used only to cross-check the geometric column mapping of entries that refer to local unknowns
    std::unordered_map<int,int> localIndexToGlobal;
    for (int irow=0;irow<solver->MatrixRowTableLength;irow++) {
      auto *row=solver->MatrixRowTable[irow];
      if (row->CornerNode==NULL || row->node==NULL) continue;
      localIndexToGlobal[row->CornerNode->LinearSolverUnknownVectorIndex]=CornerGlobal(row->node,row->i,row->j,row->k);
    }

    for (int irow=0;irow<solver->MatrixRowTableLength;irow++) {
      auto *row=solver->MatrixRowTable[irow];

      if (row->CornerNode==NULL) Fatal(__LINE__,"a matrix row without a corner node ('virtual' row) in a periodic box");
      if (row->node==NULL || IsPeriodicGhostBlock(row->node) || row->node->Thread!=PIC::ThisThread) Fatal(__LINE__,"a matrix row outside the local real blocks");
      if (row->iVar<0 || row->iVar>2) Fatal(__LINE__,"row iVar out of range");
      if (row->i<0 || row->i>=_BLOCK_CELLS_X_ || row->j<0 || row->j>=_BLOCK_CELLS_Y_ || row->k<0 || row->k>=_BLOCK_CELLS_Z_) Fatal(__LINE__,"row corner outside the block");
      if (row->CornerNode!=row->node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(row->i,row->j,row->k))) Fatal(__LINE__,"row corner node mismatch");

      const int g=CornerGlobal(row->node,row->i,row->j,row->k);
      int gc[3];
      CornerCoords(g,gc);
      S.R.push_back(3*g+row->iVar);

      std::vector<int> cols;
      bool bad=false;

      for (int e=0;e<row->nNonZeroElements;e++) {
        auto &el=row->Elements[e];
        auto &ed=row->ElementDataTable[e];
        auto it=CornerIdTable.find(el.CornerNodeID);
        if (el.node==NULL || it==CornerIdTable.end()) Fatal(__LINE__,"an element with an unknown block or corner id");
        if (ed.iVar<0 || ed.iVar>2) Fatal(__LINE__,"element iVar out of range");

        const int ge=CornerGlobal(el.node,it->second[0],it->second[1],it->second[2]);
        int ec[3];
        CornerCoords(ge,ec);
        for (int d=0;d<3;d++) {
          int dd=((ec[d]-gc[d])%P.cells[d]+P.cells[d])%P.cells[d];
          if (dd!=0 && dd!=1 && dd!=P.cells[d]-1) bad=true;
        }

        if (ed.Thread==PIC::ThisThread) {
          auto jt=localIndexToGlobal.find(ed.UnknownVectorIndex);
          if (jt==localIndexToGlobal.end() || jt->second!=ge) bad=true;
          S.nLocalChecked++;
        }

        S.col.push_back(3*ge+ed.iVar);
        S.val.push_back(ed.MatrixElementValue);
        cols.push_back(3*ge+ed.iVar);
      }

      std::sort(cols.begin(),cols.end());
      if (std::adjacent_find(cols.begin(),cols.end())!=cols.end()) bad=true;
      if (bad) S.nStructBad++;

      S.ptr.push_back((int)S.col.size());
      S.mMax=std::max(S.mMax,row->nNonZeroElements);
      S.mMin=std::min(S.mMin,row->nNonZeroElements);
      S.b.push_back(row->Rhs);
      S.x.push_back(GCV11::SolverAPI::StoredSolution(solver,row));

      double *Eth=(double*)(row->CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+ECSIM::OffsetE_HalfTimeStep);
      S.Eth.push_back(Eth[row->iVar]);
    }

    //gather layout: every global row exactly once over all ranks
    int nloc=(int)S.R.size();
    S.counts.assign(PIC::nTotalThreads,0),S.displs.assign(PIC::nTotalThreads,0);
    MPI_Allgather(&nloc,1,MPI_INT,S.counts.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    int ntot=0;
    for (int r=0;r<PIC::nTotalThreads;r++) S.displs[r]=ntot,ntot+=S.counts[r];
    if (ntot!=Nrow) Fatal(__LINE__,"the matrix rows do not cover the 3*Nc unknowns of the periodic box");
    S.Rall.assign(ntot,0);
    MPI_Allgatherv(S.R.data(),nloc,MPI_INT,S.Rall.data(),S.counts.data(),S.displs.data(),MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    std::vector<int> filled(Nrow,0);
    for (int l=0;l<ntot;l++) if (S.Rall[l]<0 || S.Rall[l]>=Nrow || filled[S.Rall[l]]++!=0) Fatal(__LINE__,"non-unique global row index");
  }

  //a row-distributed vector -> global vector replicated on every rank (indexed by the global row index)
  void ToGlobal(const std::vector<double>& loc,std::vector<double>& g) {
    std::vector<double> all(Nrow);
    MPI_Allgatherv(loc.data(),(int)loc.size(),MPI_DOUBLE,all.data(),S.counts.data(),S.displs.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);
    g.assign(Nrow,0.0);
    for (int l=0;l<Nrow;l++) g[S.Rall[l]]=all[l];
  }

  //y = A x (own loop over the stored entries; x and y global)
  void MatVec(const std::vector<double>& xg,std::vector<double>& yg) {
    std::vector<double> loc(S.R.size());
    for (size_t l=0;l<S.R.size();l++) {
      double s=0.0;
      for (int e=S.ptr[l];e<S.ptr[l+1];e++) s+=S.val[e]*xg[S.col[e]];
      loc[l]=s;
    }
    ToGlobal(loc,yg);
  }

  //z = A^T w (own scatter over the stored entries; w and z global)
  void MatTVec(const std::vector<double>& wg,std::vector<double>& zg) {
    std::vector<double> t(Nrow,0.0);
    for (size_t l=0;l<S.R.size();l++) {
      const double w=wg[S.R[l]];
      for (int e=S.ptr[l];e<S.ptr[l+1];e++) t[S.col[e]]+=S.val[e]*w;
    }
    zg.assign(Nrow,0.0);
    MPI_Allreduce(t.data(),zg.data(),Nrow,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  }

  double Dot(const std::vector<double>& a,const std::vector<double>& b) {
    double s=0.0;
    for (size_t i=0;i<a.size();i++) s+=a[i]*b[i];
    return s;
  }

  //sum of per-rank long double partial sums in rank order (deterministic, no MPI long double reduction)
  void SumLD(const long double *loc,int n,long double *glob) {
    std::vector<long double> all((size_t)n*PIC::nTotalThreads);
    MPI_Allgather(loc,n*(int)sizeof(long double),MPI_BYTE,all.data(),n*(int)sizeof(long double),MPI_BYTE,MPI_GLOBAL_COMMUNICATOR);
    for (int i=0;i<n;i++) {
      glob[i]=0.0L;
      for (int r=0;r<PIC::nTotalThreads;r++) glob[i]+=all[(size_t)r*n+i];
    }
  }

  //number of eigenvalues < lambda of the symmetric tridiagonal matrix (a: diagonal, b: off-diagonal, n)
  int SturmCount(const std::vector<double>& a,const std::vector<double>& b,int n,double lambda) {
    int cnt=0;
    double q=a[0]-lambda;
    if (q<0.0) cnt++;
    for (int i=1;i<n;i++) {
      if (q==0.0) q=1.0e-300;
      q=a[i]-lambda-b[i-1]*b[i-1]/q;
      if (q<0.0) cnt++;
    }
    return cnt;
  }

  //smallest (which=0) or largest (which=1) eigenvalue of the tridiagonal matrix by bisection
  double TridiagExtreme(const std::vector<double>& a,const std::vector<double>& b,int n,int which) {
    double lo=1.0e300,hi=-1.0e300;
    for (int i=0;i<n;i++) {
      double r=((i>0) ? fabs(b[i-1]) : 0.0)+((i<n-1) ? fabs(b[i]) : 0.0);
      lo=std::min(lo,a[i]-r),hi=std::max(hi,a[i]+r);
    }
    const int target=(which==0) ? 1 : n;   //lambda_min: count(<x)>=1 ; lambda_max: count(<x)==n
    for (int it=0;it<200;it++) {
      double mid=0.5*(lo+hi);
      if (SturmCount(a,b,n,mid)>=target) hi=mid; else lo=mid;
    }
    return 0.5*(lo+hi);
  }

  //conditioning data of the stored operator (README section 6.3)
  struct cKappa {
    bool done=false;
    double norm1=0.0,normInf=0.0,U=0.0;          //||A||_1, ||A||_inf, U=sqrt(||A||_1 ||A||_inf) (rigorous ||A||_2 bound)
    double sigmaMaxPow=0.0;                       //power estimate of sigma_max(A) (lower estimate)
    double hMin=0.0,hMax=0.0;                     //Lanczos Ritz extremes of sym(A) (hMin >= lambda_min(sym A))
    int lanczosSteps=0;
  };

  cKappa Conditioning() {
    cKappa K;

    //||A||_inf (max row sum) and ||A||_1 (max column sum) of |A|
    double rmax=0.0,rmaxG;
    std::vector<double> cs(Nrow,0.0),csG(Nrow,0.0);
    for (size_t l=0;l<S.R.size();l++) {
      double s=0.0;
      for (int e=S.ptr[l];e<S.ptr[l+1];e++) s+=fabs(S.val[e]),cs[S.col[e]]+=fabs(S.val[e]);
      rmax=std::max(rmax,s);
    }
    MPI_Allreduce(&rmax,&rmaxG,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(cs.data(),csG.data(),Nrow,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    K.normInf=rmaxG;
    K.norm1=*std::max_element(csG.begin(),csG.end());
    //outward allowance for the rounding of the two abs-sums (<= 81 and <= 2*81*np terms)
    K.U=sqrt(K.norm1*K.normInf)*(1.0+1.0e-10);

    //deterministic start vector (no RNG state of the code is touched)
    std::vector<double> v(Nrow),w,z;
    for (int i=0;i<Nrow;i++) v[i]=1.0+0.5*sin(0.7+1.6180339887*i);
    double nv=sqrt(Dot(v,v));
    for (auto& t : v) t/=nv;

    //power iteration on A^T A
    double sig2=0.0;
    for (int it=0;it<P.power_steps;it++) {
      MatVec(v,w);
      MatTVec(w,z);
      sig2=Dot(v,z);
      double nz=sqrt(Dot(z,z));
      if (!(nz>0.0)) break;
      for (int i=0;i<Nrow;i++) v[i]=z[i]/nz;
    }
    K.sigmaMaxPow=sqrt(std::max(sig2,0.0));

    //Lanczos on H = (A + A^T)/2 with full reorthogonalization
    const int m=std::min(P.lanczos_steps,Nrow);
    std::vector<std::vector<double> > V;
    std::vector<double> al,be;
    std::vector<double> q(Nrow),Aq,Atq,r(Nrow);
    for (int i=0;i<Nrow;i++) q[i]=1.0+0.5*cos(0.3+2.2360679775*i);
    nv=sqrt(Dot(q,q));
    for (auto& t : q) t/=nv;

    for (int j=0;j<m;j++) {
      V.push_back(q);
      MatVec(q,Aq);
      MatTVec(q,Atq);
      for (int i=0;i<Nrow;i++) r[i]=0.5*(Aq[i]+Atq[i]);
      double a=Dot(q,r);
      al.push_back(a);
      for (int pass=0;pass<2;pass++) for (auto& vv : V) {
        double c=Dot(vv,r);
        for (int i=0;i<Nrow;i++) r[i]-=c*vv[i];
      }
      double bnorm=sqrt(Dot(r,r));
      if (j==m-1 || !(bnorm>1.0e-13*std::max(fabs(a),1.0))) break;
      be.push_back(bnorm);
      for (int i=0;i<Nrow;i++) q[i]=r[i]/bnorm;
    }

    const int n=(int)al.size();
    be.resize(std::max(n,1),0.0);
    K.hMin=TridiagExtreme(al,be,n,0);
    K.hMax=TridiagExtreme(al,be,n,1);
    K.lanczosSteps=n;
    K.done=true;
    return K;
  }

  //---------------------------------------------------------------------------------------------
  FILE *fsolve=NULL;
  std::vector<double> EnG;     //snapshot of E^n (CurrentEOffset) at the real corners before the step

  bool InList(const std::vector<int>& l,int n) {return std::find(l.begin(),l.end(),n)!=l.end();}

  inline double gamma53(double k) {return k*U53/(1.0-k*U53);}
  inline long double gammaLD(long double k) {return k*ULD/(1.0L-k*ULD);}

  void AnalyseSolve(int n) {
    BuildLocalSystem();

    //global stored solution, RHS and fields
    std::vector<double> xg,bg,EthG,En1G,BG;
    ToGlobal(S.x,xg);
    ToGlobal(S.b,bg);
    ToGlobal(S.Eth,EthG);
    GatherCornerE(ECSIM::CurrentEOffset,En1G);
    GatherCellB(BG);

    //(i) residual in long double with the adapter's own loop; float64 value for information
    long double locLD[3]={0.0L,0.0L,0.0L},globLD[3];   //sum r^2, sum b^2, sum (|b| + sum|a x|)^2
    double locD[2]={0.0,0.0},globD[2];                  //sum r^2, sum b^2 (float64, own natural order)
    //(i-u) unpack consistency E_conv (E^{n+theta} - E^n) = x per component; also ||x||^2, ||E^n||^2 of the rows
    long int locViol=0,globViol;
    double locRatio=0.0,globRatio;
    double locN[2]={0.0,0.0},globN[2];

    for (size_t l=0;l<S.R.size();l++) {
      long double s=0.0L,as=fabsl((long double)S.b[l]);
      double sd=0.0;
      for (int e=S.ptr[l];e<S.ptr[l+1];e++) {
        long double t=(long double)S.val[e]*(long double)xg[S.col[e]];
        s+=t,as+=fabsl(t);
        sd+=S.val[e]*xg[S.col[e]];
      }
      long double r=(long double)S.b[l]-s;
      double rd=S.b[l]-sd;
      locLD[0]+=r*r,locLD[1]+=(long double)S.b[l]*(long double)S.b[l],locLD[2]+=as*as;
      locD[0]+=rd*rd,locD[1]+=S.b[l]*S.b[l];

      const double e0=EnG[S.R[l]],x=S.x[l];
      const double y=ECSIM::E_conv*(S.Eth[l]-e0);
      const double scale=U53*(fabs(x)+ECSIM::E_conv*fabs(e0));
      const double dev=fabs(y-x);
      if (dev>6.0*scale+1.0e-300) locViol++;
      if (scale>0.0) locRatio=std::max(locRatio,dev/scale);
      else if (dev>0.0) locRatio=1.0e300;
      locN[0]+=x*x,locN[1]+=e0*e0;
    }

    SumLD(locLD,3,globLD);
    MPI_Allreduce(locD,globD,2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&locViol,&globViol,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&locRatio,&globRatio,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(locN,globN,2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);

    int mMaxG,mMinG;
    long int structBadG,localCheckedG;
    MPI_Allreduce(&S.mMax,&mMaxG,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&S.mMin,&mMinG,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&S.nStructBad,&structBadG,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&S.nLocalChecked,&localCheckedG,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);

    const long double normr=sqrtl(globLD[0]),normb=sqrtl(globLD[1]),normabs=sqrtl(globLD[2]);
    const long double rhoLD=(normb>0.0L) ? normr/normb : (long double)NAN;
    const double rhoD=(globD[1]>0.0) ? sqrt(globD[0])/sqrt(globD[1]) : NAN;

    //rounding bound of a float64 evaluation of rho from the same stored data (README section 6.1), plus the
    //(negligible) bound of the long double reference itself
    const double ratio=(double)(normabs/normb);
    const double Brep=1.01*(gamma53(mMaxG+2)*ratio+(gamma53(Nrow+2)+4.0*U53)*(double)rhoLD);
    const double BLD=(double)(1.01L*(gammaLD(mMaxG+2)*(long double)ratio+gammaLD(Nrow+2)*rhoLD));

    //Phase-1b report (absent in BASELINE builds)
    GCV11::SolverAPI::cReport rep=GCV11::SolverAPI::ReadReport();
    const long double drho=rep.valid ? fabsl((long double)rep.Rho-rhoLD) : (long double)NAN;

    //(iv) hashes in canonical order: A (rows by global index, entries by global column), b, x, fields
    std::vector<double> rowHash(S.R.size());
    for (size_t l=0;l<S.R.size();l++) {
      std::vector<std::pair<int,double> > ent;
      for (int e=S.ptr[l];e<S.ptr[l+1];e++) ent.push_back({S.col[e],S.val[e]});
      std::sort(ent.begin(),ent.end(),[](const std::pair<int,double>& a,const std::pair<int,double>& b) {return a.first<b.first;});
      cFNV f;
      for (auto& p : ent) {f.addi(p.first); f.addd(p.second);}
      uint64_t hv=f.h;
      double dv;
      memcpy(&dv,&hv,sizeof(double));
      rowHash[l]=dv;
    }
    std::vector<double> rowHashG;
    ToGlobal(rowHash,rowHashG);

    cParticleSummary ps=ParticleSummary();

    //(iii) conditioning at the declared steps
    cKappa K;
    if (InList(P.kappa_steps,n)) K=Conditioning();

    if (PIC::ThisThread==0) {
      const uint64_t hA=HashDoubles(rowHashG),hb=HashDoubles(bg),hx=HashDoubles(xg),hEn=HashDoubles(EnG);
      const uint64_t hEth=HashDoubles(EthG),hEn1=HashDoubles(En1G),hB=HashDoubles(BG);

      fprintf(fsolve,"GCV11_SOLVE n=%d",n);
      fprintf(fsolve," rho_ld=%.21Le rho_d_own=%.17e norm_b=%.21Le norm_r=%.21Le norm_absAx=%.21Le",rhoLD,rhoD,normb,normr,normabs);
      fprintf(fsolve," m_max=%d m_min=%d n_rows=%d struct_bad_rows=%ld local_cols_checked=%ld B_rep=%.17e B_ld=%.17e",
          mMaxG,mMinG,Nrow,structBadG,localCheckedG,Brep,BLD);
      fprintf(fsolve," rep_valid=%d rep_rho=%.17e rep_converged=%d rep_ncalls=%d rep_niter=%ld rep_runmax_rho=%.17e drho=%.21Le",
          (int)rep.valid,rep.Rho,rep.Converged,rep.nGmresCalls,rep.nIterations,rep.RunMaxRho,drho);
      fprintf(fsolve," rep_status=%s rep_tol=%.17e rep_rho_first=%.17e rep_ncap=%d rep_min_rcond=%.17e",
          rep.Status.c_str(),rep.Tol,rep.RhoFirstCall,rep.nCallsAtCap,rep.MinRcond);
      fprintf(fsolve," unpack_viol=%ld unpack_ratio_max=%.17e norm_x=%.17e norm_En=%.17e E_conv=%.17e",
          globViol,globRatio,sqrt(globN[0]),sqrt(globN[1]),ECSIM::E_conv);
      fprintf(fsolve," hash_A=%016llx hash_b=%016llx hash_x=%016llx hash_En=%016llx hash_Eth=%016llx hash_En1=%016llx hash_B=%016llx hash_part=%016llx",
          (unsigned long long)hA,(unsigned long long)hb,(unsigned long long)hx,(unsigned long long)hEn,
          (unsigned long long)hEth,(unsigned long long)hEn1,(unsigned long long)hB,(unsigned long long)ps.hash);
      fprintf(fsolve," n_part=%ld n_part_ghost=%ld n_part_nonfinite=%ld",ps.n,ps.nGhost,ps.nNonFinite);
      if (K.done) {
        fprintf(fsolve," kappa_done=1 norm1=%.17e norminf=%.17e U=%.17e sigma_max_pow=%.17e h_min=%.17e h_max=%.17e lanczos_steps=%d",
            K.norm1,K.normInf,K.U,K.sigmaMaxPow,K.hMin,K.hMax,K.lanczosSteps);
      }
      else fprintf(fsolve," kappa_done=0");
      fprintf(fsolve,"\n");
      fflush(fsolve);

      if (InList(P.dump_steps,n)) {
        char fname[64];
        sprintf(fname,"gcv11_dump_n%04d.bin",n);
        FILE *fd=fopen(fname,"wb");
        if (fd==NULL) Fatal(__LINE__,"cannot create a dump file");
        for (auto *vec : {&xg,&bg,&EnG,&EthG,&En1G,&BG}) {
          if (fwrite(vec->data(),sizeof(double),vec->size(),fd)!=vec->size()) Fatal(__LINE__,"dump write failed");
        }
        fclose(fd);
      }
    }
  }

  //---------------------------------------------------------------------------------------------
  void WriteManifest(const GCV11::SolverAPI::cSettings& ls0,const GCV11::SolverAPI::cSettings& ls1) {
    if (PIC::ThisThread!=0) return;
    FILE *f=fopen("gcv11_manifest.txt","w");
    if (f==NULL) Fatal(__LINE__,"cannot create gcv11_manifest.txt");

    char sym[2][_MAX_STRING_LENGTH_PIC_];
    PIC::MolecularData::GetChemSymbol(sym[0],iElectron);
    PIC::MolecularData::GetChemSymbol(sym[1],iIon);

    fprintf(f,"case_id %s\nconfig %s\nunit_mode %s\nfixture %s\nelectron_model %s\npolarization %s\n",P.case_id.c_str(),P.config.c_str(),
        P.unit_mode.c_str(),P.fixture.c_str(),P.electron_model.c_str(),P.polarization.c_str());
    fprintf(f,"solver_api_mode %s\n",GCV11::SolverAPI::ModeName());
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    fprintf(f,"compiled_unit_mode NORM\n");
#else
    fprintf(f,"compiled_unit_mode SI\n");
#endif
    fprintf(f,"avx_instructions_usage_mode %d\navx_instructions_usage_mode_off %d\n",(int)_AVX_INSTRUCTIONS_USAGE_MODE_,(int)_AVX_INSTRUCTIONS_USAGE_MODE__OFF_);
    fprintf(f,"avx_matmul_on %d\n",(int)(_AVX_MATMUL_==_ON_));
    fprintf(f,"pic_matmul_mpi_multithread_on %d\n",(int)(_PIC_MATMUL_MPI_MULTITHREAD_==_PIC_MODE_ON_));
    fprintf(f,"cuda_mode_off %d\n",(int)(_CUDA_MODE_==_OFF_));
    fprintf(f,"ecsim_mode %d\necsim_mode_new %d\n",(int)_PIC_ECSIM_MODE_,(int)_PIC_ECSIM_MODE_NEW_);
    fprintf(f,"stencil_number %d\n",(int)_PIC_STENCIL_NUMBER_);
    fprintf(f,"field_solver_b_mode_center %d\n",(int)(_PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_));
    fprintf(f,"compilation_mode_mpi %d\n",(int)(_COMPILATION_MODE_==_COMPILATION_MODE__MPI_));
    fprintf(f,"block_cells %d %d %d\nghost_cells %d %d %d\n",_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_,_GHOST_CELLS_X_,_GHOST_CELLS_Y_,_GHOST_CELLS_Z_);
    fprintf(f,"mpi_ranks %d\n",PIC::nTotalThreads);
    fprintf(f,"sizeof_long_double %d\nldbl_mant_dig %d\n",(int)sizeof(long double),(int)LDBL_MANT_DIG);
    fprintf(f,"electron_species %d %s\nion_species %d %s\n",iElectron,sym[0],iIon,sym[1]);
    fprintf(f,"electron_is_gc %d\nion_is_gc %d\n",(int)PIC::GYROKINETIC::IsGuidingCenterSpecies(iElectron),(int)PIC::GYROKINETIC::IsGuidingCenterSpecies(iIon));
    fprintf(f,"polarization_enabled %d\n",(int)PIC::GYROKINETIC::Implicit::PolarizationEnabled);
    fprintf(f,"allow_experimental_gc_coupling %d\n",(int)ECSIM::AllowExperimentalGuidingCenterCoupling);
    fprintf(f,"electron_mass_kg %.17e\nelectron_charge_C %.17e\nion_mass_kg %.17e\nion_charge_C %.17e\n",
        PIC::MolecularData::GetMass(iElectron),PIC::MolecularData::GetElectricCharge(iElectron),
        PIC::MolecularData::GetMass(iIon),PIC::MolecularData::GetElectricCharge(iIon));
    fprintf(f,"electron_weight %.17e\nion_weight %.17e\n",PIC::ParticleWeightTimeStep::GlobalParticleWeight[iElectron],PIC::ParticleWeightTimeStep::GlobalParticleWeight[iIon]);
    fprintf(f,"global_time_step %.17e\n",PIC::ParticleWeightTimeStep::GlobalTimeStep[0]);
    fprintf(f,"ecsim_dtTotal %.17e\necsim_cDt %.17e\necsim_theta %.17e\necsim_LightSpeed %.17e\n",ECSIM::dtTotal,ECSIM::cDt,ECSIM::theta,ECSIM::LightSpeed);
    fprintf(f,"ecsim_E_conv %.17e\necsim_B_conv %.17e\necsim_mass_conv %.17e\necsim_charge_conv %.17e\necsim_length_conv %.17e\n",
        ECSIM::E_conv,ECSIM::B_conv,ECSIM::mass_conv,ECSIM::charge_conv,ECSIM::length_conv);
    fprintf(f,"solver_EFieldTol %.17e\nsolver_EFieldIter %.17e\n",PIC::CPLR::FLUID::EFieldTol,PIC::CPLR::FLUID::EFieldIter);
    fprintf(f,"ls_settings %s\n",P.ls_settings.c_str());
    fprintf(f,"ls_declared %.17e %d %d %s %s\n",P.ls.Tol,P.ls.MaxIterPerCall,P.ls.MaxRestarts,P.ls.Preconditioner.c_str(),P.ls.ResidualPolicy.c_str());
    fprintf(f,"ls_readback_before_apply %d %.17e %d %d %s %s\n",(int)ls0.valid,ls0.Tol,ls0.MaxIterPerCall,ls0.MaxRestarts,ls0.Preconditioner.c_str(),ls0.ResidualPolicy.c_str());
    fprintf(f,"ls_readback_after_apply %d %.17e %d %d %s %s\n",(int)ls1.valid,ls1.Tol,ls1.MaxIterPerCall,ls1.MaxRestarts,ls1.Preconditioner.c_str(),ls1.ResidualPolicy.c_str());
    fprintf(f,"cell_size %.17e\ncells %d %d %d\nppc %d %d %d\nn_steps %d\nparticles_total %ld\nreal_corners %d\nunknowns %d\n",
        h,P.cells[0],P.cells[1],P.cells[2],P.ppc[0],P.ppc[1],P.ppc[2],P.n_steps,nExpectedParticles,Nc,Nrow);
    fprintf(f,"B0 %.17e %.17e %.17e\nnumber_density %.17e\ndt %.17e\n",P.B0[0],P.B0[1],P.B0[2],P.number_density,P.dt);
    fclose(f);
  }
}

using namespace GCV11;

int main(int argc,char **argv) {
  PIC::InitMPI();
  PIC::Init_BeforeParser();

  const char *fparams=getenv("GCV11_PARAMS");
  ReadParams((fparams!=NULL) ? fparams : "gcv11.params");

  //a configuration that needs the Phase-1b API cannot run on a build without it: SKIPPED, nothing else done
  if (P.ls_settings=="explicit" && !GCV11::SolverAPI::ApiAvailable()) {
    if (PIC::ThisThread==0) {
      FILE *f=fopen("gcv11_skipped.txt","w");
      if (f!=NULL) {fprintf(f,"SKIPPED: configuration %s needs the Phase-1b solver API; build mode %s\n",P.config.c_str(),GCV11::SolverAPI::ModeName()); fclose(f);}
      printf("GCV11_SKIPPED configuration %s needs the Phase-1b solver API (build mode %s)\n",P.config.c_str(),GCV11::SolverAPI::ModeName());
    }
    MPI_Finalize();
    return EXIT_SUCCESS;
  }

  for (int d=0;d<3;d++) xmin[d]=P.xmin[d],xmax[d]=P.xmax[d];

  //deterministic run: the fixture uses no random numbers; the seed is fixed anyway
  rnd_seed(100);

  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::BC::ExternalBoundary::Periodic::Init(xmin,xmax,LocalResolution);

  if (PIC::Mesh::mesh->ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("gcv11_mesh.msh");
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
  else {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    PIC::Mesh::mesh->readMeshFile("gcv11_mesh.msh");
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

  ElectronGC=(P.electron_model=="GC");
  PIC::GYROKINETIC::SetGuidingCenterSpecies(iElectron,ElectronGC);
  PIC::GYROKINETIC::SetGuidingCenterSpecies(iIon,false);
  if (PIC::GYROKINETIC::IsGuidingCenterSpecies(iElectron)!=ElectronGC || PIC::GYROKINETIC::IsGuidingCenterSpecies(iIon)) Fatal(__LINE__,"GC species flags not set");

  PIC::GYROKINETIC::Implicit::PolarizationEnabled=(P.polarization=="on");
  if (ElectronGC) ECSIM::AllowExperimentalGuidingCenterCoupling=true;   //proposal D1 run-time guard opt-in (GC runs)

  PIC::ParticleWeightTimeStep::LocalTimeStep=LocalTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();

  PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();

  const double Nppc=(double)P.ppc[0]*P.ppc[1]*P.ppc[2];
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(iElectron,P.number_density*h*h*h/Nppc);
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(iIon,P.number_density*h*h*h/Nppc);

  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();

  CheckMesh();
  if (PIC::ParticleWeightTimeStep::GlobalTimeStep[0]!=P.dt) Fatal(__LINE__,"the global time step differs from the declared dt");

  ECSIM::SetIC=SetIC;
  ECSIM::Init_IC();

  //pre-Phase-1b solver controls (as in every existing ECSIM test driver; production defaults are not edited)
  PIC::CPLR::FLUID::EFieldTol=P.solver_tol;
  PIC::CPLR::FLUID::EFieldIter=P.solver_max_iter;

  //Phase-1b settings: read back the defaults, apply an explicit configuration, read back again
  GCV11::SolverAPI::cSettings ls0=GCV11::SolverAPI::Read(),ls1;
  if (P.ls_settings=="explicit") {
    std::string err;
    if (!GCV11::SolverAPI::Apply(P.ls,err)) Fatal(__LINE__,"cannot apply the Phase-1b settings: "+err);
  }
  ls1=GCV11::SolverAPI::Read();

  PIC::BC::ExternalBoundary::UpdateData();

  nExpectedParticles=2L*Nc*(long int)Nppc;
  long int nInjected=PrepopulateDomain();
  if (nInjected!=nExpectedParticles) Fatal(__LINE__,"unexpected number of injected particles");

  PIC::BC::ExternalBoundary::UpdateData();

  BuildCornerIdTable();
  WriteManifest(ls0,ls1);

  if (PIC::ThisThread==0) {
    fsolve=fopen("gcv11_solver.dat","w");
    if (fsolve==NULL) Fatal(__LINE__,"cannot create gcv11_solver.dat");
    fprintf(fsolve,"# GCV-11 solve records (README section 7): one line per step n = 1..n_steps, key=value; build mode %s, config %s, case %s\n",
        GCV11::SolverAPI::ModeName(),P.config.c_str(),P.case_id.c_str());
    fflush(fsolve);

    FILE *fl=fopen("gcv11_dump_layout.txt","w");
    if (fl!=NULL) {
      fprintf(fl,"# gcv11_dump_nNNNN.bin: float64, native byte order, concatenated arrays in this order\n");
      fprintf(fl,"x %d    stored final solution (Gaussian unknown), global row 3*g+c\n",Nrow);
      fprintf(fl,"b %d    stored RHS row->Rhs\n",Nrow);
      fprintf(fl,"En %d   E^n (CurrentEOffset before the step), corner g, component c\n",Nrow);
      fprintf(fl,"Eth %d  E^{n+theta} (OffsetE_HalfTimeStep after the step)\n",Nrow);
      fprintf(fl,"En1 %d  E^{n+1} (CurrentEOffset after the step)\n",Nrow);
      fprintf(fl,"B %d    centre B (CurrentBOffset after the step), cell g, component c\n",Nrow);
      fprintf(fl,"g = gx + %d*(gy + %d*gz)\n",P.cells[0],P.cells[1]);
      fclose(fl);
    }
  }

  for (int n=1;n<=P.n_steps;n++) {
    GatherCornerE(ECSIM::CurrentEOffset,EnG);

    if (PIC::ThisThread==0) {printf("GCV11_STEP_BEGIN %d\n",n); fflush(stdout);}
    PIC::TimeStep();
    if (PIC::ThisThread==0) {printf("GCV11_STEP_END %d\n",n); fflush(stdout);}

    AnalyseSolve(n);

    //as in the existing periodic ECSIM drivers: refresh the periodic 'ghost' blocks after the step
    PIC::BC::ExternalBoundary::UpdateData();
  }

  if (PIC::ThisThread==0) {
    fprintf(fsolve,"# GCV11_COMPLETED %d\n",P.n_steps);
    fclose(fsolve);
    printf("GCV11: completed %d steps\n",P.n_steps);
    fflush(stdout);
  }

  MPI_Finalize();
  return EXIT_SUCCESS;
}
