/*
 * GCV-03a (provisional ID) -- production-path driver for the uniform (k=0) cold magnetized
 * two-species plasma oscillation, used to verify that the non-AVX
 * PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell builds a current J and a mass matrix M
 * whose charge/mass units are consistent with the Lapenta2017 mover and with the Gaussian ECSIM
 * field equations, in both _PIC_FIELD_SOLVER_INPUT_UNIT_ modes (NORM and SI).
 *
 * See README.md in this directory for the full test specification (derivation, oracle,
 * acceptance criteria, status semantics).
 *
 * What this driver does (and does NOT do)
 * ---------------------------------------
 *  - It sets up a triply periodic box with the production periodic-mesh generator
 *    (PIC::BC::ExternalBoundary::Periodic), a uniform magnetic field B0 (center nodes),
 *    E = 0 (corner nodes), and a "quiet start": every cell holds the same regular sub-lattice of
 *    N_l^3 particles per species, and all particles of a species share one velocity v_s0.
 *    For any common displacement such a lattice deposits an exactly uniform CIC density, so all
 *    fields stay uniform and every curl term of the ECSIM step vanishes.  The production step
 *    then reduces to the implicit-midpoint map of the linear ODE (Gaussian form, NORM c=1)
 *        dE/dt   = -4 pi sum_s q_s n_s v_s          (SI: -(1/eps0) sum_s q_s n_s v_s)
 *        dv_s/dt = (q_s/m_s) (E + v_s x B0/c)        (SI: no 1/c)
 *    which the independent oracle (oracle/gcv03a_oracle.py) integrates.
 *  - It advances the system ONLY through PIC::TimeStep() (-> ExecutionTrackFieldSolverECSIM:
 *    ECSIM::TimeStep [GMRES solve for E^{n+theta}, UpdateB, UpdateE], PIC::Mover::MoveParticles
 *    [Lapenta2017], particle exchange, ECSIM::UpdateJMassMatrix [ProcessCell]).
 *  - The diagnostics are read-only: after every step it averages the corner E^{n+1}, the
 *    velocities of each species, sum |v|^2, max |B - B0| over the center nodes, and records the
 *    energies the code itself reports.  No force law, deposition, field update or particle
 *    push is duplicated here.
 *
 * Inputs: the run-time parameter file gcv03a.params (copied by run_gcv03a.sh from
 * gcv03a_params_{norm,si}.txt), or the file named by the environment variable GCV03A_PARAMS.
 * The SAME file is read by the oracle.
 *
 * Outputs (rank 0, current directory):
 *   gcv03a_code_manifest.txt  key/value record of the values the executable actually uses
 *   gcv03a_diag.dat           one row per time level n = 0..n_steps (format in the header)
 */

#include "pic.h"
#include "constants.h"

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cmath>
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

#include "ECSIMUniformOscillation.dfn"

#include "Exosphere.dfn"
#include "Exosphere.h"

//the energies the ECSIM solver itself reports (file-scope globals of src/pic/pic_field_solver_ecsim.cpp:200-201;
//valid on rank 0 after the MPI_Reduce in UpdateJMassMatrix()/UpdateE()); recorded for information only
extern double TotalParticleEnergy;
extern double TotalWaveEnergy;

//domain limits used by the periodic mesh generator (set from the parameter file before the mesh is built)
double xmin[3]={0.0,0.0,0.0};
double xmax[3]={0.0,0.0,0.0};

namespace GCV03a {

  //---------------------------------------------------------------------------------------------
  //declared run-time inputs (units: those in which the build STORES the quantities --
  //normalized in NORM mode; m, s, m/s, m^-3, T in SI mode)
  struct cParams {
    std::string unit_mode;
    int n_steps=-1;
    double dt=-1.0;
    double xmin=0.0,xmax=0.0;
    int cells_per_dim=-1;
    int particles_per_cell_dim=-1;
    double lattice_offset_electron[3]={-1,-1,-1},lattice_offset_ion[3]={-1,-1,-1};
    double number_density=-1.0;
    double B0[3]={0.0,0.0,0.0};
    double v0_electron[3]={0.0,0.0,0.0},v0_ion[3]={0.0,0.0,0.0};
    double solver_tol=-1.0;
    int solver_max_iter=-1;
  } P;

  double h=0.0;              //cell size, h=(xmax-xmin)/cells_per_dim
  int iElectron=-1,iIon=-1;  //species indices (charge <0 and >0)
  long int nExpectedParticlesPerSpecies=0;

  //abort on every rank with a message (AMPS' exit() prints the location and calls MPI_Abort)
  void Fatal(int line,const std::string& msg) {
    exit(line,__FILE__,("GCV03a: "+msg).c_str());
  }

  //read "key value [value value]" lines; '#' starts a comment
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
    P.n_steps=(int)num(get("n_steps",1)[0]);
    P.dt=num(get("dt",1)[0]);
    P.xmin=num(get("xmin",1)[0]);
    P.xmax=num(get("xmax",1)[0]);
    P.cells_per_dim=(int)num(get("cells_per_dim",1)[0]);
    P.particles_per_cell_dim=(int)num(get("particles_per_cell_dim",1)[0]);
    P.number_density=num(get("number_density",1)[0]);
    P.solver_tol=num(get("solver_tol",1)[0]);
    P.solver_max_iter=(int)num(get("solver_max_iter",1)[0]);

    for (int d=0;d<3;d++) {
      P.lattice_offset_electron[d]=num(get("lattice_offset_electron",3)[d]);
      P.lattice_offset_ion[d]=num(get("lattice_offset_ion",3)[d]);
      P.B0[d]=num(get("B0",3)[d]);
      P.v0_electron[d]=num(get("v0_electron",3)[d]);
      P.v0_ion[d]=num(get("v0_ion",3)[d]);
      if (!(P.lattice_offset_electron[d]>0.0 && P.lattice_offset_electron[d]<1.0 &&
            P.lattice_offset_ion[d]>0.0 && P.lattice_offset_ion[d]<1.0)) Fatal(__LINE__,"lattice offsets must be in (0,1)");
    }

    if (P.n_steps<1 || !(P.dt>0.0) || !(P.xmax>P.xmin) || P.cells_per_dim<1 || P.particles_per_cell_dim<1 ||
        !(P.number_density>0.0) || !(P.solver_tol>0.0) || P.solver_max_iter<1) Fatal(__LINE__,"invalid parameter values");

    //the compiled unit mode must be the declared one
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    if (P.unit_mode!="NORM") Fatal(__LINE__,"the executable is built with _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ but the parameter file declares "+P.unit_mode);
#elif _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
    if (P.unit_mode!="SI") Fatal(__LINE__,"the executable is built with _PIC_FIELD_SOLVER_INPUT_UNIT_SI_ but the parameter file declares "+P.unit_mode);
#else
#error "GCV03a: unknown _PIC_FIELD_SOLVER_INPUT_UNIT_"
#endif

    h=(P.xmax-P.xmin)/P.cells_per_dim;
  }

  //---------------------------------------------------------------------------------------------
  //'ghost' blocks of the periodic boundary conditions are the blocks at the boundary of the extended domain
  bool IsPeriodicGhostBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    for (int iface=0;iface<6;iface++) if (node->GetNeibFace(iface,0,0,PIC::Mesh::mesh)==NULL) return true;
    return false;
  }

  //---------------------------------------------------------------------------------------------
  //requested resolution: the periodic mesh generator (pic_bc_periodic.cpp:GetBoundaryExtensionLength) then
  //makes 4 blocks per direction in the extended domain [xmin-L/2,xmax+L/2], i.e. 2x2x2 real blocks of
  //_BLOCK_CELLS_^3 cells with cell size L/(2*_BLOCK_CELLS_) (verified in CheckMesh())
  double LocalResolution(double *x) {
    return 1.05*sqrt(3.0)*h;
  }

  double LocalTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
    return P.dt;
  }

  //---------------------------------------------------------------------------------------------
  //verify that the generated mesh is the declared one: 8 real blocks, cell size h in every direction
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
  //initial fields: E=0 at every corner node (current and half time level), B=B0 at every center node
  //(current and previous level).  All allocated nodes of the local blocks, ghost cells included, are set
  //(a uniform state is its own periodic image); the periodic exchange is called afterwards anyway.
  void SetIC() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;

      for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) continue;

        char *offset=CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        for (int d=0;d<3;d++) {
          ((double*)(offset+CurrentEOffset))[d]=0.0;
          ((double*)(offset+OffsetE_HalfTimeStep))[d]=0.0;
        }
      }

      for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        if (CenterNode==NULL) continue;

        char *offset=CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        ((double*)(offset+CurrentBOffset))[BxOffsetIndex]=P.B0[0];
        ((double*)(offset+CurrentBOffset))[ByOffsetIndex]=P.B0[1];
        ((double*)(offset+CurrentBOffset))[BzOffsetIndex]=P.B0[2];
        ((double*)(offset+PrevBOffset))[BxOffsetIndex]=P.B0[0];
        ((double*)(offset+PrevBOffset))[ByOffsetIndex]=P.B0[1];
        ((double*)(offset+PrevBOffset))[BzOffsetIndex]=P.B0[2];
      }
    }

    PIC::BC::ExternalBoundary::UpdateData();
  }

  //---------------------------------------------------------------------------------------------
  //quiet start: in every cell of every real block, N_l^3 particles per species at
  //   x_d = x_cell_min_d + h*(i_d + f_d)/N_l,   i_d = 0..N_l-1,   f_d = lattice offset of the species,
  //all with the species velocity v_s0.  Particle weight w = n h^3 / N_l^3 (set globally per species).
  long int PrepopulateDomain() {
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    const int Nl=P.particles_per_cell_dim;
    long int nLocal=0,nGlobal=0;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int kc=0;kc<nCell[2];kc++) for (int jc=0;jc<nCell[1];jc++) for (int ic=0;ic<nCell[0];ic++) {
        const int ind[3]={ic,jc,kc};

        for (int s=0;s<2;s++) {
          int spec=(s==0) ? iElectron : iIon;
          double *f=(s==0) ? P.lattice_offset_electron : P.lattice_offset_ion;
          double *v=(s==0) ? P.v0_electron : P.v0_ion;

          for (int c=0;c<Nl;c++) for (int b=0;b<Nl;b++) for (int a=0;a<Nl;a++) {
            const int sub[3]={a,b,c};
            double x[3],vp[3];

            for (int d=0;d<3;d++) {
              x[d]=node->xmin[d]+h*(ind[d]+(sub[d]+f[d])/Nl);
              vp[d]=v[d];
            }

            PIC::ParticleBuffer::InitiateParticle(x,vp,NULL,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);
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
  FILE *fdiag=NULL;

  void Diagnostics(int n) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;

    //pass 1: sums
    //  sum[0..2]  sum_c E_c          sum[3] sum_c |E_c|^2     sum[4] number of real corners
    //  sum[5..7]  sum_p v_p (e)      sum[8] sum_p |v_p|^2 (e) sum[9] N_e
    //  sum[10..12] sum_p v_p (i)     sum[13] sum_p |v_p|^2 (i) sum[14] N_i
    //  sum[15]    particles found in periodic ghost blocks (must be 0 after a completed step)
    double sum[16],sumG[16];
    double mx[2]={0.0,0.0},mxG[2];   //max |B_cur-B0|, max |B_prev-B0| over real center nodes
    for (int i=0;i<16;i++) sum[i]=0.0;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;
      const bool ghost=IsPeriodicGhostBlock(node);

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        //particles of the cell
        long int ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

        while (ptr!=-1) {
          if (ghost) sum[15]+=1.0;
          else {
            double v[3];
            int spec=PIC::ParticleBuffer::GetI(ptr);
            int o=(spec==iElectron) ? 5 : 10;

            PIC::ParticleBuffer::GetV(v,ptr);
            for (int d=0;d<3;d++) sum[o+d]+=v[d];
            sum[o+3]+=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
            sum[o+4]+=1.0;
          }

          ptr=PIC::ParticleBuffer::GetNext(ptr);
        }

        if (ghost) continue;

        //corner (i,j,k): each real corner node is visited once (the corner at i=_BLOCK_CELLS_X_ belongs to the next block)
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        double *E=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+CurrentEOffset);

        for (int d=0;d<3;d++) sum[d]+=E[d];
        sum[3]+=E[0]*E[0]+E[1]*E[1]+E[2]*E[2];
        sum[4]+=1.0;

        //center node (i,j,k)
        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        char *offset=CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        double *Bc=(double*)(offset+CurrentBOffset),*Bp=(double*)(offset+PrevBOffset);
        double dc=0.0,dp=0.0;

        for (int d=0;d<3;d++) dc+=pow(Bc[d]-P.B0[d],2),dp+=pow(Bp[d]-P.B0[d],2);
        mx[0]=std::max(mx[0],sqrt(dc));
        mx[1]=std::max(mx[1],sqrt(dp));
      }
    }

    MPI_Allreduce(sum,sumG,16,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(mx,mxG,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    double Emean[3],vemean[3],vimean[3];
    for (int d=0;d<3;d++) {
      Emean[d]=sumG[d]/sumG[4];
      vemean[d]=sumG[5+d]/sumG[9];
      vimean[d]=sumG[10+d]/sumG[14];
    }

    //pass 2: largest deviation from the domain mean (uniformity of the state)
    double dev[3]={0.0,0.0,0.0},devG[3];

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        long int ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

        while (ptr!=-1) {
          double v[3],t=0.0;
          int spec=PIC::ParticleBuffer::GetI(ptr);
          double *vm=(spec==iElectron) ? vemean : vimean;

          PIC::ParticleBuffer::GetV(v,ptr);
          for (int d=0;d<3;d++) t+=pow(v[d]-vm[d],2);
          if (spec==iElectron) dev[1]=std::max(dev[1],sqrt(t));
          else dev[2]=std::max(dev[2],sqrt(t));

          ptr=PIC::ParticleBuffer::GetNext(ptr);
        }

        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        double *E=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+CurrentEOffset);
        double t=0.0;

        for (int d=0;d<3;d++) t+=pow(E[d]-Emean[d],2);
        dev[0]=std::max(dev[0],sqrt(t));
      }
    }

    MPI_Allreduce(dev,devG,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    if (PIC::ThisThread==0) {
      double t=n*PIC::ParticleWeightTimeStep::GlobalTimeStep[0];
      //code-reported energies are produced inside PIC::TimeStep(); at n=0 they have not been computed yet
      double codeParticleEnergy=(n==0) ? 0.0 : TotalParticleEnergy;
      double codeWaveEnergy=(n==0) ? 0.0 : TotalWaveEnergy;

      fprintf(fdiag,"%d %.17e  %.17e %.17e %.17e %.17e %.17e  %.17e %.17e %.17e %.17e %.17e  %.17e %.17e %.17e %.17e %.17e  %.0f %.0f %.0f %.0f  %.17e %.17e  %.17e %.17e\n",
          n,t,
          Emean[0],Emean[1],Emean[2],devG[0],sumG[3]/sumG[4],
          vemean[0],vemean[1],vemean[2],devG[1],sumG[8],
          vimean[0],vimean[1],vimean[2],devG[2],sumG[13],
          sumG[9],sumG[14],sumG[15],sumG[4],
          mxG[0],mxG[1],
          codeParticleEnergy,codeWaveEnergy);
      fflush(fdiag);
    }
  }

  //---------------------------------------------------------------------------------------------
  //record what the executable actually uses (cross-checked against the declared inputs by gcv03a_check.py)
  void WriteManifest() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    if (PIC::ThisThread!=0) return;

    FILE *f=fopen("gcv03a_code_manifest.txt","w");
    if (f==NULL) Fatal(__LINE__,"cannot create gcv03a_code_manifest.txt");

    char sym[2][_MAX_STRING_LENGTH_PIC_];
    PIC::MolecularData::GetChemSymbol(sym[0],iElectron);
    PIC::MolecularData::GetChemSymbol(sym[1],iIon);

    fprintf(f,"unit_mode %s\n",P.unit_mode.c_str());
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
    fprintf(f,"cell_size %.17e\n",h);
    fprintf(f,"n_steps %d\n",P.n_steps);
    fprintf(f,"particles_per_species %ld\n",nExpectedParticlesPerSpecies);
    fprintf(f,"B0 %.17e %.17e %.17e\n",P.B0[0],P.B0[1],P.B0[2]);
    fprintf(f,"v0_electron %.17e %.17e %.17e\n",P.v0_electron[0],P.v0_electron[1],P.v0_electron[2]);
    fprintf(f,"v0_ion %.17e %.17e %.17e\n",P.v0_ion[0],P.v0_ion[1],P.v0_ion[2]);
    fclose(f);
  }
}

using namespace GCV03a;

int main(int argc,char **argv) {
  PIC::InitMPI();
  PIC::Init_BeforeParser();

  //declared inputs
  const char *fparams=getenv("GCV03A_PARAMS");
  ReadParams((fparams!=NULL) ? fparams : "gcv03a.params");

  for (int d=0;d<3;d++) xmin[d]=P.xmin,xmax[d]=P.xmax;

  //deterministic run: no random numbers are used, the seed is fixed anyway
  rnd_seed(100);

  //mesh: periodic boundary conditions (the generator adds the layer of 'ghost' blocks around the domain)
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::BC::ExternalBoundary::Periodic::Init(xmin,xmax,LocalResolution);

  if (PIC::Mesh::mesh->ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("gcv03a_mesh.msh");
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
  else {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    PIC::Mesh::mesh->readMeshFile("gcv03a_mesh.msh");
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

  //time step
  PIC::ParticleWeightTimeStep::LocalTimeStep=LocalTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();

  PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();

  //particle weight w = n h^3 / N_l^3 (n = declared number density of each species)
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

  //linear-solver controls of the test (production defaults in src/pic/pic_fluid.cpp:48-49 are not edited)
  PIC::CPLR::FLUID::EFieldTol=P.solver_tol;
  PIC::CPLR::FLUID::EFieldIter=P.solver_max_iter;

  PIC::BC::ExternalBoundary::UpdateData();

  //particles
  nExpectedParticlesPerSpecies=(long int)P.cells_per_dim*P.cells_per_dim*P.cells_per_dim*(long int)Nppc;
  long int nInjected=PrepopulateDomain();
  if (nInjected!=2*nExpectedParticlesPerSpecies) Fatal(__LINE__,"unexpected number of injected particles");

  PIC::BC::ExternalBoundary::UpdateData();

  WriteManifest();

  if (PIC::ThisThread==0) {
    fdiag=fopen("gcv03a_diag.dat","w");
    if (fdiag==NULL) Fatal(__LINE__,"cannot create gcv03a_diag.dat");

    fprintf(fdiag,"# GCV-03a diagnostics (units of the build: %s). Row n = state after n calls of PIC::TimeStep().\n",P.unit_mode.c_str());
    fprintf(fdiag,"# columns:\n");
    fprintf(fdiag,"#  1 n   2 t\n");
    fprintf(fdiag,"#  3-5 <E> over real corners (CurrentE = E^n)   6 max_c|E_c-<E>|   7 <|E|^2> over real corners\n");
    fprintf(fdiag,"#  8-10 <v_e>   11 max_p|v_p-<v_e>|   12 sum_p |v_p|^2 (electrons)\n");
    fprintf(fdiag,"# 13-15 <v_i>   16 max_p|v_p-<v_i>|   17 sum_p |v_p|^2 (ions)\n");
    fprintf(fdiag,"# 18 N_e  19 N_i  20 particles in periodic ghost blocks  21 number of real corners\n");
    fprintf(fdiag,"# 22 max|B-B0| (CurrentB)  23 max|B-B0| (PrevB) over real center nodes\n");
    fprintf(fdiag,"# 24 TotalParticleEnergy  25 TotalWaveEnergy as reported by ECSIM on rank 0 (information only; 0 at n=0)\n");
  }

  //time level 0
  Diagnostics(0);

  for (int n=1;n<=P.n_steps;n++) {
    PIC::TimeStep();

    //as in the existing periodic ECSIM drivers (test/srcFastWave/main.cpp): refresh the periodic 'ghost' blocks
    PIC::BC::ExternalBoundary::UpdateData();

    Diagnostics(n);
  }

  if (PIC::ThisThread==0) {
    fprintf(fdiag,"# GCV03A_COMPLETED %d\n",P.n_steps);
    fclose(fdiag);
    printf("GCV03A: completed %d steps\n",P.n_steps);
  }

  MPI_Finalize();
  return EXIT_SUCCESS;
}
