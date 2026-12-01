/*
 * GCV-01 (provisional label) -- production-path test of the guiding-centre (GC) magnetization current
 * deposited by the non-AVX PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell, called through the
 * production PIC::FieldSolver::Electromagnetic::ECSIM::UpdateJMassMatrix().
 *
 * The full specification (purpose, oracle, units, acceptance) is in README.md next to this file.
 *
 * Built with an input file that defines _GCV01_AMR_MODE_ = _PIC_MODE_ON_ (input/test/gc-magnetization-amr-*.input),
 * this file runs the AMR-interface case instead (README section 19, driver in gcv01_amr.h): single GC markers
 * next to a 2:1 coarse/fine interface in an affine B field.  The description below is that of the regular cases.
 *
 * What this driver does (thin adapter, no test-only physics and no test-only deposition):
 *   1. builds the production periodic mesh (PIC::BC::ExternalBoundary::Periodic, as test/srcFastWave),
 *      checks the geometry: real domain [-8h,8h]^3, 16 cells per direction, block = 8^3 cells;
 *   2. per case: writes a uniform magnetic field B0*b into both centre-node B buffers (CurrentBOffset and
 *      PrevBOffset; ProcessCell reads B through CurrentBOffset), synchronizes ghost blocks with the
 *      production UpdateData();
 *   3. loads a deterministic lattice of GC electron markers: K^3 markers per cell at the cell-local
 *      midpoints xi=(k+1/2)/K, statistical weight w_p = W0*f_p, W0 = n0 h^3/K^3 (global species weight),
 *      f_p = 1 + a*X_g (individual weight correction, X_g = marker coordinate along the gradient axis g),
 *      magnetic moment mu (uniform), V = 0, v_par = 0, v_drift = 0;
 *   4. calls PIC::BC::ExternalBoundary::Periodic::ExchangeParticles() and ECSIM::UpdateJMassMatrix() --
 *      the same two calls, in the same order, as the production PIC::TimeStep (src/pic/pic_time_step.cpp);
 *   5. dumps CornerJ (and, if _PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ is ON, the electron corner
 *      moments) at every corner node of every local real block, plus a JSON file with the fixture.
 *
 * Physics being tested (see README section 2/6):
 *   GC marker dipole  m_p = -mu*w_p*b ,  M(x) = sum_p m_p delta(x - X_p),
 *   J_M = c curl M (Gaussian; c = ECSIM::LightSpeed, 1 in NORM mode, c_code [cm/s] in SI mode).
 *   For uniform b, mu and n = n0(1 + a x_g):  J_M = c mu n0 a (b x g_hat)   (uniform in space).
 *   SI build: CornerJ is Gaussian [statA/cm^2] = 1e-5*c_code*J_SI[A/m^2], with J_SI = mu[J/T] n[m^-3] a[m^-1].
 *
 * Units used for the fixture (named constants below):
 *   NORM: code length unit, normalized B, normalized mu, number density per code volume.
 *   SI  : metres, Tesla, J/T, m^-3; ECSIM converts internally to cgs (length_conv=100, B_conv=1e4).
 *
 * Failure behaviour: any inconsistency of the fixture or of the mesh with the expectations (geometry,
 * marker count, missing corner node, missing GC flag) stops the run through AMPS exit() with a message,
 * which the run script classifies as ERROR.
 *
 * Command line:
 *   -out DIR          output directory of the node dumps and of the meta files (default ".")
 *   -no-gc-override   do NOT set PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling
 *                     before UpdateJMassMatrix().  The production run-time guard (proposal D1,
 *                     ECSIM::CheckGuidingCenterCouplingAllowed) then decides from the environment variable
 *                     AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM alone: unset -> the run must stop in the first
 *                     UpdateJMassMatrix() (guard case G1), =1 -> the run must proceed and pass (guard case G2).
 *                     README section 17.  Without the option the driver opts in (the regular GCV-01 cases).
 */

#include "pic.h"
#include "constants.h"
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
#include "ecsim/gc_magnetization.h"
#endif

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <sys/stat.h>

#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "meshAMRgeneric.h"

#include "GCMagnetizationCurrent.dfn"

#include "Exosphere.dfn"
#include "Exosphere.h"

// AMR-interface case (README section 19, gcv01_amr.h).  It is selected at compile time by the input files
// input/test/gc-magnetization-amr-*.input ('define _GCV01_AMR_MODE_ _PIC_MODE_ON_', MeshType=non_uniform).
// The regular GCV-01 input files do not define the macro: their build is the regular GCV-01 driver below,
// unchanged (domain, mesh, cases, dumps).
#ifndef _GCV01_AMR_MODE_
#define _GCV01_AMR_MODE_ _PIC_MODE_OFF_
#endif

//======================================================================================================
// Named fixture parameters (README section 5).  Nothing below is tuned; the values are physically
// plausible O(1) (NORM) or magnetospheric (SI) numbers.  They are written to <case>.meta.json so that
// the independent oracle (gcv01_oracle.py) uses exactly the same inputs.
//======================================================================================================
namespace GCV01 {
  // markers per cell and per axis: K^3 markers at xi=(k+1/2)/K, k=0..K-1 (midpoint lattice)
  const int K = 3;

  // cells per direction in the real (periodic) domain; fixed by the mesh construction below
  const int NCellsPerDirection = 16;

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  const char *UnitMode = "NORM";
  const double h   = 1.0;          // cell size [code length]
  const double B0  = 1.0;          // |B| [normalized]
  const double Mu  = 0.37;         // magnetic moment per physical particle [normalized]
  const double N0  = 2.0;          // reference GC number density [per code volume]
  const double Dt  = 1.0;          // time step [normalized]; does not enter J_M
#elif _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
  const char *UnitMode = "SI";
  const double h   = 1024.0;           // cell size [m]  (power-of-two scaling of the NORM mesh numbers)
  const double B0  = 1.0e-8;           // |B| [T] (10 nT)
  const double Mu  = 1.602176634e-10;  // [J/T] = 10 eV / 10 nT
  const double N0  = 5.0e6;            // [m^-3]
  const double Dt  = 1.0e-3;           // [s]; does not enter J_M
#else
#error "GCV-01: unknown _PIC_FIELD_SOLVER_INPUT_UNIT_"
#endif

  // density gradient: n(x) = n0 (1 + a x_g); a*(L/2) = 0.5 so 0.5 n0 <= n <= 1.5 n0 inside the box
  const double A = 1.0/(16.0*h);

  // NORM only: normalization scales used to build PIC::Units::Factors.  They enter only the charge/mass
  // conversion of ProcessCell (irrelevant for J_M because V=0) and the v_normal diagnostic below.
  const double NormLengthSI = 1.0e3;     // [m]
  const double NormSpeedSI  = 1.0e5;     // [m/s]
  const double NormMassSI   = 1.67262192369e-27; // [kg] (proton mass)

  struct cCase {
    const char *name;
    double b[3];   // unit vector of B (normalized below)
    int grad_axis; // 0,1,2 = x,y,z; -1 = uniform density
    bool magneticRamp=false;
  };

  // README section 5, table "Cases"
  const cCase CaseTable[] = {
    {"a_bz_gx",    {0.0,0.0,1.0}, 0},
    {"b_obl_gx",   {1.0,2.0,2.0}, 0},
    {"c_null_obl", {1.0,2.0,2.0},-1},
    {"d_bz_gy",    {0.0,0.0,1.0}, 1},
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
    {"e_bz_magnetic_ramp",{0.0,0.0,1.0},-1,true},
#endif
  };
  const int nCases = sizeof(CaseTable)/sizeof(CaseTable[0]);

  int eSpec=-1;            // GC electron species
  std::string OutDir=".";  // output directory (-out DIR)

  // -no-gc-override: the driver does not opt in to the experimental GC + ECSIM coupling (README section 17)
  bool NoGcOverride=false;
}

#if _GCV01_AMR_MODE_ == _PIC_MODE_ON_
//------------------------------------------------------------------------------------------------------
// AMR-interface case (README section 19.4): geometry in units of the coarse cell size h
//------------------------------------------------------------------------------------------------------
namespace GCV01AMR {
  const double HalfBoxCells=24.0;          // user box [-24h,24h]^3 (6 coarse blocks of 8h per direction)
  const double CubeHalfCells=8.0;          // refined cube [-8h,8h]^3 (cells h/2)
  const double FineRequestHalfCells=6.5;   // fine resolution requested where max_i |x_i| < 6.5h (see below)
}

// the user requested domain (before the production periodic BC adds the ghost-block layer of thickness 8h)
double xmin[3]={-GCV01AMR::HalfBoxCells*GCV01::h,-GCV01AMR::HalfBoxCells*GCV01::h,-GCV01AMR::HalfBoxCells*GCV01::h};
double xmax[3]={ GCV01AMR::HalfBoxCells*GCV01::h, GCV01AMR::HalfBoxCells*GCV01::h, GCV01AMR::HalfBoxCells*GCV01::h};
#else
// the user requested domain (before the production periodic BC adds the ghost-block layer)
double xmin[3]={-8.0*GCV01::h,-8.0*GCV01::h,-8.0*GCV01::h};
double xmax[3]={ 8.0*GCV01::h, 8.0*GCV01::h, 8.0*GCV01::h};
#endif

//------------------------------------------------------------------------------------------------------
// Requested mesh resolution: the same construction as test/srcFastWave ((sqrt(3)+0.1)*h with h=1 there),
// scaled by h.  With L=16h and 8 cells per block the production periodic BC then builds 4 blocks per
// direction (2 real + 2 ghost), cell size h.  The geometry is verified in CheckGeometry().
//
// AMR-interface case (README section 19.4): L=48h; the periodic BC adds one ghost-block layer of 8h and
// requests the boundary resolution (sqrt(3)+0.1)h in the outer block layers, so the coarse cell is h.  The
// mesh builder evaluates the request at all corner nodes of a block including its ghost layer (one cell), so
// the request (sqrt(3)+0.1)h/2 for max_i|x_i| < 6.5h refines exactly the 2^3 coarse blocks of [-8h,8h]^3 (the
// probes of e.g. [0,8h]^3 span [-h,9h]^3 and include such points) and none of their neighbours (the probes of
// e.g. [8h,16h]x[0,8h]^2 have x >= 7h).  The geometry is verified in GCV01AMR::CheckGeometry().
double LocalResolution(double *x) {
#if _GCV01_AMR_MODE_ == _PIC_MODE_ON_
  const double rc=(sqrt(3.0)+0.1)*GCV01::h;
  const double m=std::max(fabs(x[0]),std::max(fabs(x[1]),fabs(x[2])));

  return (m<GCV01AMR::FineRequestHalfCells*GCV01::h) ? 0.5*rc : rc;
#else
  return (sqrt(3.0)+0.1)*GCV01::h;
#endif
}

double localTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
  return GCV01::Dt;
}

//------------------------------------------------------------------------------------------------------
// A block is a 'real' block if none of its faces is at the external boundary of the extended domain
// (the production criterion used by UpdateJMassMatrix and by test/srcFastWave; boundary blocks are the
// 'ghost' blocks of the periodic BC).
bool IsRealBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
  if (node->block==NULL) return false;
  for (int iface=0;iface<6;iface++) if (node->GetNeibFace(iface,0,0,PIC::Mesh::mesh)==NULL) return false;
  return true;
}

//------------------------------------------------------------------------------------------------------
void CleanParticles() {
  for (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->BranchBottomNodeList;node!=NULL;node=node->nextBranchBottomNode) if (node->block!=NULL) {
    long int *FirstCellParticleTable=node->block->FirstCellParticleTable;
    if (FirstCellParticleTable==NULL) continue;

    for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
      long int *ptr=FirstCellParticleTable+(i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k));
      while ((*ptr)!=-1) PIC::ParticleBuffer::DeleteParticle(*ptr,*ptr);
    }
  }
}

//------------------------------------------------------------------------------------------------------
// Uniform magnetic field B0*b in the production ECSIM centre-node storage (code units: normalized in
// NORM mode, Tesla in SI mode; ProcessCell multiplies by B_conv).  Both time levels are written because
// ProcessCell/UpdateJMassMatrix read the level addressed by CurrentBOffset; writing PrevBOffset too keeps
// the state consistent whatever the swap parity is.  All allocated centre nodes (including ghost cells
// and ghost blocks) are written; the production UpdateData() is then called as in a regular SetIC.
// The electric field is set to zero (it does not enter J).
void SetUniformFields(const double *b,bool magneticRamp=false) {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  const int nCenter=_TOTAL_BLOCK_CELLS_X_*_TOTAL_BLOCK_CELLS_Y_*_TOTAL_BLOCK_CELLS_Z_;
  const int nCorner=(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1);

  for (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->BranchBottomNodeList;node!=NULL;node=node->nextBranchBottomNode) if (node->block!=NULL) {
    for (int n=0;n<nCenter;n++) {
      PIC::Mesh::cDataCenterNode *center=node->block->GetCenterNode(n);
      if (center==NULL) continue;

      char *offset=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
      double *Bcur=(double*)(offset+CurrentBOffset);
      double *Bprev=(double*)(offset+PrevBOffset);

      double field=GCV01::B0;
      if (magneticRamp) {
        // Periodic sample index of this centre, including AMPS ghost blocks.
        const int i=n%_TOTAL_BLOCK_CELLS_X_-_GHOST_CELLS_X_;
        const double width=xmax[0]-xmin[0];
        const double x=node->xmin[0]+(i+0.5)*GCV01::h;
        const double wrapped=x-width*std::floor((x-xmin[0])/width);
        field*=1.0+GCV01::A*wrapped;
      }
      Bcur[BxOffsetIndex]=field*b[0],Bcur[ByOffsetIndex]=field*b[1],Bcur[BzOffsetIndex]=field*b[2];
      Bprev[BxOffsetIndex]=field*b[0],Bprev[ByOffsetIndex]=field*b[1],Bprev[BzOffsetIndex]=field*b[2];
    }

    for (int n=0;n<nCorner;n++) {
      PIC::Mesh::cDataCornerNode *corner=node->block->GetCornerNode(n);
      if (corner==NULL) continue;

      char *offset=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
      for (int d=0;d<3;d++) {
        ((double*)(offset+CurrentEOffset))[ExOffsetIndex+d]=0.0;
        ((double*)(offset+OffsetE_HalfTimeStep))[ExOffsetIndex+d]=0.0;
      }
    }
  }

  PIC::BC::ExternalBoundary::UpdateData();
}

// ECSIM SetIC callback used by the production Init_IC(): zero E, B along z (overwritten per case)
void SetIC() {
  const double bz[3]={0.0,0.0,1.0};
  SetUniformFields(bz);
}

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
// A cache must preserve the uncached field gather, including arithmetic
// order. Use a nonuniform B ramp and two nonuniform electric time levels.
// Visiting a spline knot before the cell interior exercises slots that
// were initially absent from the stencil because their weight and slope
// were both zero. Reuse the cache across block and cell changes here to
// exercise its keys explicitly.
void CheckFieldStencilCache() {
  namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
  const double bz[3]={0.0,0.0,1.0};
  SetUniformFields(bz,true);
  const double points[][3]={{0.0,0.25,0.5},{0.25,0.25,0.5},{0.75,0.5,0.75},
      {1.0,0.5,0.75},{1.25,0.5,0.75},{7.75,0.5,0.75},{8.0,0.5,0.75}};
  const int components[3]={FS::ExOffsetIndex,FS::EyOffsetIndex,FS::EzOffsetIndex};
  FS::GCFieldStencilCache cache;
  int localPoints=0;
  for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;++ib) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[ib];
    if (!node->block || node->Thread!=PIC::ThisThread || !IsRealBlock(node)) continue;
    for (int k=0;k<=_BLOCK_CELLS_Z_;++k) for (int j=0;j<=_BLOCK_CELLS_Y_;++j) for (int i=0;i<=_BLOCK_CELLS_X_;++i) {
      auto* corner=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
      char* data=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
      const int index[3]={i,j,k};
      for (int d=0;d<3;++d) {
        const double x=node->xmin[d]+index[d]*GCV01::h;
        const double width=xmax[d]-xmin[d];
        const double coordinate=(x-xmin[d])/width;
        const double value=1.0+d+coordinate-std::floor(coordinate);
        reinterpret_cast<double*>(data+FS::CurrentEOffset)[components[d]]=value;
        reinterpret_cast<double*>(data+FS::OffsetE_HalfTimeStep)[components[d]]=2.0*value;
      }
    }

    for (const auto& point:points) {
      double x[3];
      for (int d=0;d<3;++d) x[d]=node->xmin[d]+GCV01::h*point[d];
      double b[3],bCached[3],grad[3][3],gradCached[3][3];
      FS::GetGCMagneticFieldAndGradient(b,grad,x,node,FS::CurrentBOffset);
      FS::GetGCMagneticFieldAndGradient(bCached,gradCached,x,node,FS::CurrentBOffset,&cache);
      if (std::memcmp(b,bCached,sizeof b) || std::memcmp(grad,gradCached,sizeof grad))
        exit(__LINE__,__FILE__,"GCV-01 ERROR: cached magnetic gather differs");
      for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
        double electric[3],electricCached[3];
        FS::GetGCElectricField(electric,x,node,offset);
        FS::GetGCElectricField(electricCached,x,node,offset,&cache);
        if (std::memcmp(electric,electricCached,sizeof electric))
          exit(__LINE__,__FILE__,"GCV-01 ERROR: cached electric gather differs");
      }
      ++localPoints;
    }
  }
  int globalPoints=0;
  MPI_Allreduce(&localPoints,&globalPoints,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (globalPoints!=8*static_cast<int>(sizeof points/sizeof points[0]))
    exit(__LINE__,__FILE__,"GCV-01 ERROR: incomplete cached gather coverage");
  if (PIC::ThisThread==0) printf("GCV-01: cached and uncached field gathers agree bitwise at %d points\n",globalPoints);
}
#endif

//------------------------------------------------------------------------------------------------------
long int GlobalParticleNumber() {
  long int nLocal=PIC::ParticleBuffer::GetAllPartNum(),nGlobal=0;
  MPI_Allreduce(&nLocal,&nGlobal,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return nGlobal;
}

//------------------------------------------------------------------------------------------------------
// Geometry check: every local real block has 8^3 cells of size h (|dx-h| <= 1e-12 h); the real blocks
// tile exactly the user box [xmin,xmax]; there are 8 real blocks globally.
void CheckGeometry(int &nRealBlocksLocal,int &nRealBlocksGlobal) {
  nRealBlocksLocal=0;
  const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};

  if ((nCell[0]!=8)||(nCell[1]!=8)||(nCell[2]!=8)) exit(__LINE__,__FILE__,"GCV-01 ERROR: BlockCells must be 8,8,8");

  for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
    if ((node->Thread!=PIC::ThisThread)||(IsRealBlock(node)==false)) continue;

    nRealBlocksLocal++;

    for (int d=0;d<3;d++) {
      double dx=(node->xmax[d]-node->xmin[d])/nCell[d];

      if (fabs(dx-GCV01::h)>1.0e-12*GCV01::h) exit(__LINE__,__FILE__,"GCV-01 ERROR: cell size of a real block differs from h");
      if ((node->xmin[d]<xmin[d]-1.0e-9*GCV01::h)||(node->xmax[d]>xmax[d]+1.0e-9*GCV01::h)) exit(__LINE__,__FILE__,"GCV-01 ERROR: a real block lies outside the user box");
    }
  }

  MPI_Allreduce(&nRealBlocksLocal,&nRealBlocksGlobal,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (nRealBlocksGlobal!=8) exit(__LINE__,__FILE__,"GCV-01 ERROR: expected 8 real blocks (2 per direction)");

  for (int d=0;d<3;d++) {
    if ((fabs(PIC::BC::ExternalBoundary::Periodic::xminOriginal[d]-xmin[d])>1.0e-12*GCV01::h)||
        (fabs(PIC::BC::ExternalBoundary::Periodic::L[d]-16.0*GCV01::h)>1.0e-12*GCV01::h)) {
      exit(__LINE__,__FILE__,"GCV-01 ERROR: periodic box differs from [-8h,8h]");
    }
  }
}

//------------------------------------------------------------------------------------------------------
// Load the deterministic GC marker lattice (README section 5) into the local real blocks.
long int LoadLattice(const GCV01::cCase &c) {
  namespace PB=PIC::ParticleBuffer;
  const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  long int nLoaded=0;

  // v_normal = sqrt(2 mu |B| / m): kept consistent with mu; it enters only the energy diagnostic
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  const double mass=picunits::si2no_m(PIC::MolecularData::GetMass(GCV01::eSpec),PIC::Units::Factors);
#else
  const double mass=PIC::MolecularData::GetMass(GCV01::eSpec);
#endif
  const double vperp=sqrt(2.0*GCV01::Mu*GCV01::B0/mass);

  for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
    if ((node->Thread!=PIC::ThisThread)||(IsRealBlock(node)==false)) continue;

    double dx[3];
    for (int d=0;d<3;d++) dx[d]=(node->xmax[d]-node->xmin[d])/nCell[d];

    for (int k=0;k<nCell[2];k++) for (int j=0;j<nCell[1];j++) for (int i=0;i<nCell[0];i++) {
      const int ind[3]={i,j,k};

      for (int sz=0;sz<GCV01::K;sz++) for (int sy=0;sy<GCV01::K;sy++) for (int sx=0;sx<GCV01::K;sx++) {
        const int sub[3]={sx,sy,sz};
        double X[3],v[3]={0.0,0.0,0.0};

        // marker at the midpoint of sub-cell (sx,sy,sz) of cell (i,j,k)
        for (int d=0;d<3;d++) X[d]=node->xmin[d]+(ind[d]+(sub[d]+0.5)/GCV01::K)*dx[d];

        // individual weight correction: f_p = 1 + a*X_g  (uniform case: 1)
        double f=(c.grad_axis>=0) ? 1.0+GCV01::A*X[c.grad_axis] : 1.0;
        // Each loop iteration replaces the entire prescribed lattice and
        // calls the production deposit without advancing time. This fixture
        // loads the known cell directly, independent of the runtime inlet.
        long& head=node->block->FirstCellParticleTable[i+nCell[0]*(j+nCell[1]*k)];
        PB::byte *pd=PB::GetParticleDataPointer(PB::GetNewParticle(head,true));
        PB::SetX(X,pd);
        PB::SetV(v,pd);
        PB::SetI(GCV01::eSpec,pd);
        PB::SetIndividualStatWeightCorrection(f,pd);

        PB::SetVParallel(0.0,pd);
        PB::SetVNormal(vperp,pd);
        PB::SetMagneticMoment(GCV01::Mu,pd);

        double vdrift[3]={0.0,0.0,0.0};
        PIC::GYROKINETIC::SetV_drift(vdrift,pd);

        // read-back check of the state that ProcessCell uses
        if ((PB::GetIndividualStatWeightCorrection(pd)!=f)||(PB::GetMagneticMoment(pd)!=GCV01::Mu)) {
          exit(__LINE__,__FILE__,"GCV-01 ERROR: particle state read-back mismatch");
        }

        nLoaded++;
      }
    }
  }

  return nLoaded;
}

//------------------------------------------------------------------------------------------------------
// Dump all corner nodes of the local real blocks: global lattice index, position, CornerJ[3] and
// (moments builds) the 10 electron corner moments.  Values are printed with 17 significant digits.
void DumpNodes(const GCV01::cCase &c) {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  char fname[4096];

  snprintf(fname,sizeof(fname),"%s/%s.rank%04d.dat",GCV01::OutDir.c_str(),c.name,PIC::ThisThread);
  FILE *fout=fopen(fname,"w");
  if (fout==NULL) exit(__LINE__,__FILE__,"GCV-01 ERROR: cannot open the node dump file");

  fprintf(fout,"# GCV-01 node dump: case=%s rank=%d unit=%s\n",c.name,PIC::ThisThread,GCV01::UnitMode);
  fprintf(fout,"# columns: blockTempID i j k ix iy iz x y z Jx Jy Jz");
#if _PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ == _PIC_MODE_ON_
  fprintf(fout," Rho RhoUx RhoUy RhoUz RhoUxUx RhoUyUy RhoUzUz RhoUxUy RhoUyUz RhoUxUz");
#endif
  fprintf(fout,"\n");

  for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
    if ((node->Thread!=PIC::ThisThread)||(IsRealBlock(node)==false)) continue;

    double dx[3];
    for (int d=0;d<3;d++) dx[d]=(node->xmax[d]-node->xmin[d])/nCell[d];

    for (int k=0;k<=nCell[2];k++) for (int j=0;j<=nCell[1];j++) for (int i=0;i<=nCell[0];i++) {
      const int ind[3]={i,j,k};
      PIC::Mesh::cDataCornerNode *corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      if (corner==NULL) exit(__LINE__,__FILE__,"GCV-01 ERROR: missing corner node in a real block");

      double x[3];
      long int gidx[3];
      for (int d=0;d<3;d++) {
        x[d]=node->xmin[d]+ind[d]*dx[d];
        gidx[d]=lround((x[d]-xmin[d])/GCV01::h);
      }

      double *base=(double*)(corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
      double *J=base+JxOffsetIndex;
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
      if (c.magneticRamp) {
        // A nonzero grad-B drift contributes to the velocity current in
        // this case. Read the magnetization that took the same exchange.
        if (Magnetization::CornerCurrentOffset<0) exit(__LINE__,__FILE__,"GCV-01 ERROR: missing magnetization current slot");
        J=reinterpret_cast<double*>(corner->GetAssociatedDataBufferPointer()+Magnetization::CornerCurrentOffset);
      }
#endif

      fprintf(fout,"%ld %d %d %d %ld %ld %ld %.17e %.17e %.17e %.17e %.17e %.17e",
        (long)node->Temp_ID,i,j,k,gidx[0],gidx[1],gidx[2],x[0],x[1],x[2],J[0],J[1],J[2]);

#if _PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ == _PIC_MODE_ON_
      double *S=base+SpeciesDataIndex[GCV01::eSpec];
      const int idx[10]={Rho_,RhoUx_,RhoUy_,RhoUz_,RhoUxUx_,RhoUyUy_,RhoUzUz_,RhoUxUy_,RhoUyUz_,RhoUxUz_};
      for (int n=0;n<10;n++) fprintf(fout," %.17e",S[idx[n]]);
#endif

      fprintf(fout,"\n");
    }
  }

  fclose(fout);
}

//------------------------------------------------------------------------------------------------------
// Fixture description for the oracle (rank 0)
void WriteMeta(const GCV01::cCase &c,const double *b,long int nBefore,long int nAfter,int nRealBlocksGlobal,const std::vector<int> &RealBlocksPerRank) {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  if (PIC::ThisThread!=0) return;

  char fname[4096];
  snprintf(fname,sizeof(fname),"%s/%s.meta.json",GCV01::OutDir.c_str(),c.name);
  FILE *f=fopen(fname,"w");
  if (f==NULL) exit(__LINE__,__FILE__,"GCV-01 ERROR: cannot open the meta file");

  const double W0=PIC::ParticleWeightTimeStep::GlobalParticleWeight[GCV01::eSpec];

  fprintf(f,"{\n");
  fprintf(f,"  \"test\": \"GCV-01\",\n  \"case\": \"%s\",\n  \"unit_mode\": \"%s\",\n",c.name,GCV01::UnitMode);
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  fprintf(f,"  \"magnetic_pair\": \"s2\",\n  \"magnetic_ramp\": %s,\n",c.magneticRamp ? "true" : "false");
#endif
  fprintf(f,"  \"moments_on_corner\": %s,\n",(_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_==_PIC_MODE_ON_) ? "true" : "false");
  fprintf(f,"  \"light_speed_code\": %.17e,\n  \"length_conv\": %.17e,\n  \"B_conv\": %.17e,\n  \"mass_conv\": %.17e,\n  \"charge_conv\": %.17e,\n",
    LightSpeed,length_conv,B_conv,mass_conv,charge_conv);
  fprintf(f,"  \"h\": %.17e,\n  \"n_cells_per_direction\": %d,\n  \"markers_per_axis_K\": %d,\n",GCV01::h,GCV01::NCellsPerDirection,GCV01::K);
  fprintf(f,"  \"W0_global_weight\": %.17e,\n  \"n0\": %.17e,\n  \"a\": %.17e,\n  \"mu\": %.17e,\n  \"B0\": %.17e,\n",W0,GCV01::N0,GCV01::A,GCV01::Mu,GCV01::B0);
  fprintf(f,"  \"b\": [%.17e, %.17e, %.17e],\n  \"grad_axis\": %d,\n",b[0],b[1],b[2],c.grad_axis);
  fprintf(f,"  \"x_min\": [%.17e, %.17e, %.17e],\n  \"x_max\": [%.17e, %.17e, %.17e],\n",xmin[0],xmin[1],xmin[2],xmax[0],xmax[1],xmax[2]);
  fprintf(f,"  \"n_markers_expected\": %ld,\n  \"n_markers_before_exchange\": %ld,\n  \"n_markers_after_exchange\": %ld,\n",
    (long)GCV01::NCellsPerDirection*GCV01::NCellsPerDirection*GCV01::NCellsPerDirection*GCV01::K*GCV01::K*GCV01::K,nBefore,nAfter);
  fprintf(f,"  \"n_ranks\": %d,\n  \"n_real_blocks_global\": %d,\n  \"real_blocks_per_rank\": [",PIC::nTotalThreads,nRealBlocksGlobal);
  for (size_t r=0;r<RealBlocksPerRank.size();r++) fprintf(f,"%s%d",(r==0) ? "" : ", ",RealBlocksPerRank[r]);
  fprintf(f,"],\n");
  fprintf(f,"  \"electron_spec\": %d,\n  \"electron_is_gc_species\": %s,\n",GCV01::eSpec,PIC::GYROKINETIC::IsGuidingCenterSpecies(GCV01::eSpec) ? "true" : "false");
  fprintf(f,"  \"macros\": {\"_PIC_GYROKINETIC_MODEL_MODE_\": %d, \"_USE_MAGNETIC_MOMENT_\": %d, \"_USE_PARTICLE_V_PARALLEL_NORM_\": %d, \"_PIC_FIELD_SOLVER_B_MODE_\": %d, \"_AVX_INSTRUCTIONS_USAGE_MODE_\": %d, \"_COMPILATION_MODE_\": %d, \"_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_\": %d, \"_PIC_BC__PERIODIC_MODE_\": %d, \"_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_\": %d, \"_PIC_DEBUGGER_MODE_\": %d},\n",
    _PIC_GYROKINETIC_MODEL_MODE_,_USE_MAGNETIC_MOMENT_,_USE_PARTICLE_V_PARALLEL_NORM_,_PIC_FIELD_SOLVER_B_MODE_,_AVX_INSTRUCTIONS_USAGE_MODE_,_COMPILATION_MODE_,_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_,_PIC_BC__PERIODIC_MODE_,_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_,_PIC_DEBUGGER_MODE_);
  // provenance of the run-time guard decision (README section 17): did the driver set the opt-in flag, and
  // was AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM equal to "1" (the value the production guard accepts)
  const char *env=getenv("AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM");
  fprintf(f,"  \"driver_sets_gc_coupling_flag\": %s,\n  \"env_AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM_is_1\": %s,\n",
    GCV01::NoGcOverride ? "false" : "true",((env!=NULL)&&(strcmp(env,"1")==0)) ? "true" : "false");
  fprintf(f,"  \"rnd_seed\": 100,\n  \"driver_status\": \"complete\"\n}\n");
  fclose(f);
}

#if _GCV01_AMR_MODE_ == _PIC_MODE_ON_
#include "gcv01_amr.h"
#endif

//======================================================================================================
int main(int argc,char **argv) {
  PIC::InitMPI();

  for (int i=1;i<argc;i++) {
    if ((strcmp(argv[i],"-out")==0)&&(i+1<argc)) GCV01::OutDir=argv[++i];
    else if (strcmp(argv[i],"-no-gc-override")==0) GCV01::NoGcOverride=true;
  }

  if ((GCV01::NoGcOverride==true)&&(PIC::ThisThread==0)) {
    // this line is required by the positive guard case G2 (README section 17): it shows that the option was honoured
    printf("GCV-01: -no-gc-override: the driver does not set ECSIM::AllowExperimentalGuidingCenterCoupling (the guard decides from AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM)\n");
    fflush(stdout);
  }

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  PIC::FieldSolver::Electromagnetic::ECSIM::Magnetization::KeepMagnetizationCurrent=true;
#endif
  PIC::Init_BeforeParser();

  // NORM: PIC::Units::Factors is used by ProcessCell's charge/mass conversion (not by J_M)
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  PIC::Units::Factors=picunits::build({GCV01::NormLengthSI,GCV01::NormSpeedSI,GCV01::NormMassSI});
#endif

  rnd_seed(100);

  // production periodic mesh (as test/srcFastWave); the mesh is always rebuilt (no cached mesh file)
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::BC::ExternalBoundary::Periodic::Init(xmin,xmax,LocalResolution);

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

  // GC species: electrons; H+ (declared, not loaded) is full orbit
  GCV01::eSpec=_ELECTRON_SPEC_;
  if ((GCV01::eSpec<0)||(GCV01::eSpec>=PIC::nTotalSpecies)) exit(__LINE__,__FILE__,"GCV-01 ERROR: no electron species");
  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::GYROKINETIC::SetGuidingCenterSpecies(s,s==GCV01::eSpec);
  if (PIC::GYROKINETIC::IsGuidingCenterSpecies(GCV01::eSpec)==false) exit(__LINE__,__FILE__,"GCV-01 ERROR: electron GC flag not set");

  PIC::ParticleWeightTimeStep::LocalTimeStep=localTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();

  PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();

#if _GCV01_AMR_MODE_ == _PIC_MODE_ON_
  // AMR-interface case (README section 19): its own weight, geometry check, fixture, deposit and dump
  GCV01AMR::Run(argc,argv);

  MPI_Finalize();
  return EXIT_SUCCESS;
#endif

  // global species weight W0 = n0 h^3 / K^3 (number of physical particles per marker before f_p)
  const double W0=GCV01::N0*GCV01::h*GCV01::h*GCV01::h/(GCV01::K*GCV01::K*GCV01::K);
  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,W0);

  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();

  PIC::FieldSolver::Electromagnetic::ECSIM::SetIC=SetIC;
  PIC::FieldSolver::Electromagnetic::ECSIM::Init_IC();
  PIC::BC::ExternalBoundary::UpdateData();

  int nRealBlocksLocal,nRealBlocksGlobal;
  CheckGeometry(nRealBlocksLocal,nRealBlocksGlobal);
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  CheckFieldStencilCache();
#endif

  std::vector<int> RealBlocksPerRank(PIC::nTotalThreads,0);
  MPI_Gather(&nRealBlocksLocal,1,MPI_INT,RealBlocksPerRank.data(),1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);

  if (PIC::ThisThread==0) {
    printf("GCV-01: unit=%s ranks=%d real blocks=%d LightSpeed=%.17e length_conv=%e B_conv=%e W0=%.17e\n",
      GCV01::UnitMode,PIC::nTotalThreads,nRealBlocksGlobal,PIC::FieldSolver::Electromagnetic::ECSIM::LightSpeed,
      PIC::FieldSolver::Electromagnetic::ECSIM::length_conv,PIC::FieldSolver::Electromagnetic::ECSIM::B_conv,W0);
  }

  const long int nExpected=(long)GCV01::NCellsPerDirection*GCV01::NCellsPerDirection*GCV01::NCellsPerDirection*GCV01::K*GCV01::K*GCV01::K;

  for (int ic=0;ic<GCV01::nCases;ic++) {
    const GCV01::cCase &c=GCV01::CaseTable[ic];

    double b[3],nb=sqrt(c.b[0]*c.b[0]+c.b[1]*c.b[1]+c.b[2]*c.b[2]);
    for (int d=0;d<3;d++) b[d]=c.b[d]/nb;

    CleanParticles();
    if (GlobalParticleNumber()!=0) exit(__LINE__,__FILE__,"GCV-01 ERROR: particles left after cleaning");

    SetUniformFields(b,c.magneticRamp);
    LoadLattice(c);

    long int nBefore=GlobalParticleNumber();
    if (nBefore!=nExpected) exit(__LINE__,__FILE__,"GCV-01 ERROR: marker count mismatch after loading");

    // production order (pic_time_step.cpp): periodic particle exchange, then the J/mass-matrix deposit
    PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();

    long int nAfter=GlobalParticleNumber();
    if (nAfter!=nExpected) exit(__LINE__,__FILE__,"GCV-01 ERROR: marker count mismatch after the periodic exchange");

    // GC species with ECSIM are blocked by the production run-time guard (proposal D1) because the
    // self-consistent coupling is not qualified.  This verification test examines only the deposit of
    // UpdateJMassMatrix(), so it opts in explicitly; the guard prints its warning once.
    // With -no-gc-override the driver does not opt in, and the guard decides from the environment variable
    // AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM alone (guard cases G1/G2, README section 17).
    if (GCV01::NoGcOverride==false) PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling=true;
    PIC::FieldSolver::Electromagnetic::ECSIM::UpdateJMassMatrix();

    DumpNodes(c);
    WriteMeta(c,b,nBefore,nAfter,nRealBlocksGlobal,RealBlocksPerRank);

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) printf("GCV-01: case %s done (markers=%ld)\n",c.name,nAfter);
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) printf("GCV-01: driver finished\n");

  MPI_Finalize();
  return EXIT_SUCCESS;
}
