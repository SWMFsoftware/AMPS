/*
 * GCV-01, AMR-interface case (README section 19) -- thin driver of the production deposit on a mesh with a
 * 2:1 refinement jump inside the real domain.  Included by main.cpp only when the input file defines
 * _GCV01_AMR_MODE_ = _PIC_MODE_ON_ (input/test/gc-magnetization-amr-*.input, MeshType=non_uniform).
 *
 * Purpose: verify that ECSIM::ProcessCell reads the cell-centred B of every interpolation-stencil cell from
 * the cell the stencil names, also when the stencil (CellCentered::Linear::InitStencil ->
 * GetTriliniarInterpolationMutiBlockStencil) takes cells of a neighbouring block of the other refinement
 * level (finding F23).  The observables are the corner current of single isolated GC markers placed on both
 * sides of the coarse/fine interface, the gyrotropic corner moments (moments builds) and the GC energy
 * diagnostic.  The oracle (gcv01_amr_oracle.py) is evaluated from the exact affine field.
 *
 * What the driver does (no test-only physics, no deposition code):
 *   1. builds the production periodic mesh on the user box [-24h,24h]^3 with a resolution request that
 *      refines exactly the cube [-8h,8h]^3 to cells h/2 (coarse cells h elsewhere), and checks it;
 *   2. writes the affine field B(x) = B0 (b0 + G x/h) at the position of every allocated centre node of every
 *      allocated block (both B buffers), E = 0 at every corner node, calls the production UpdateData(), and
 *      checks that every real cell still holds the written value;
 *   3. loads one GC electron marker per tested cell (positions: README section 19.5), V = 0, v_par = 0,
 *      v_drift = 0, magnetic moment mu, individual weight correction f_p = 1 + id/64;
 *   4. calls the production Periodic::ExchangeParticles() and ECSIM::UpdateJMassMatrix();
 *   5. dumps CornerJ (and the electron corner moments in moments builds) at the 8 corner nodes of the cell of
 *      every marker, read from the marker's own block on its own rank, and writes the fixture to meta.json;
 *   6. with -probe-field-matrix: then calls the production ECSIM::BuildMatrix() once and reports whether it
 *      returned (information only: no claim about the AMR field operator).
 *
 * Units: as the regular GCV-01 cases (main.cpp, README section 5): NORM code units, or SI (m, T, J/T, m^-3).
 * Failure behaviour: any fixture or geometry inconsistency stops the run through AMPS exit() with a message
 * starting with "GCV-01-AMR ERROR" (classified ERROR by the run script).
 */

#ifndef _GCV01_AMR_H_
#define _GCV01_AMR_H_

#include <set>
#include <algorithm>

// PIC::GYROKINETIC::Implicit::PolarizationEnabled (recorded in meta.json, information only)
#include "gyro/gc_implicit_response.h"

// the production GC energy diagnostic (pic_field_solver_ecsim.cpp, global, reduced to rank 0 by UpdateJMassMatrix)
extern double TotalParticleEnergy;

namespace GCV01AMR {
  //--------------------------------------------------------------------------------------------------
  // Geometry (README section 19.4), in units of the coarse cell size h = GCV01::h
  //--------------------------------------------------------------------------------------------------
  // HalfBoxCells, CubeHalfCells and FineRequestHalfCells are declared in main.cpp (used by LocalResolution)
  const int nCoarseRealBlocksExpected=6*6*6-8;  // 6^3 coarse blocks of 8h, minus the refined 2^3
  const int nFineRealBlocksExpected=8*8;         // 8 coarse blocks of the cube -> 8 fine blocks each

  //--------------------------------------------------------------------------------------------------
  // Field (README section 19.5): B(x) = B0 (b0 + G x/h), code units (NORM normalized, SI Tesla).
  // G is trace-free (div B = 0).  The values are dyadic (exact in binary) except b0 = (1,2,2)/3.
  //--------------------------------------------------------------------------------------------------
  const double b0[3]={1.0/3.0,2.0/3.0,2.0/3.0};
  const double G[3][3]={{ 1.0/64.0, 2.0/64.0,-1.0/64.0},
                        {-1.0/64.0,-2.0/64.0, 2.0/64.0},
                        { 2.0/64.0, 1.0/64.0, 1.0/64.0}};

  const char *CaseName="amr_faces";

  struct cMarker {
    int id;
    std::string group;  // C_ms, C_tl, F_cs, F_bl, F_tl, C_far, F_far (README section 19.5)
    int axis,side;      // interface plane x_axis = side*8h (-1,0 for the far controls)
    double x[3];        // position [code length]
    double f;           // individual statistical-weight correction
    bool fine;          // the marker lies inside the refined cube
  };

  std::vector<cMarker> Markers;
  bool ProbeFieldMatrix=false;

  // B(x) in code units; the same expression is used for writing and for the read-back check
  inline void AffineB(const double *x,double *B) {
    for (int d=0;d<3;d++) {
      B[d]=GCV01::B0*(b0[d]+(G[d][0]*x[0]+G[d][1]*x[1]+G[d][2]*x[2])/GCV01::h);
    }
  }

  //--------------------------------------------------------------------------------------------------
  // Marker table (README section 19.5).  All coordinates are multiples of h/128 (exact in binary).
  //   per face of the cube (axis a, side s; tangential axes t1=(a+1)%3, t2=(a+2)%3):
  //     coarse side, in the coarse block [8h,16h] (s=+1) or [-16h,-8h] (s=-1) along a, [0,8h]^2 tangential:
  //       distance d from the interface 4/64, 16/64, 28/64 h (C_ms: < h/2, multi-block stencil), 48/64 h (C_tl);
  //     fine side, in the fine block [4h,8h] (s=+1) or [-8h,-4h] (s=-1) along a, [-4h,0]^2 tangential:
  //       distance 8/64 h (F_cs: < 1/2 fine cell, coarse stencil), 24/64 h (F_bl: blended), 48/64 h (F_tl).
  //   two far controls: one coarse, one fine cell with an in-block trilinear stencil.
  //--------------------------------------------------------------------------------------------------
  void BuildMarkerTable() {
    const double ct[4][2]={{2.0+19.0/64.0,2.0+37.0/64.0},{2.0+45.0/64.0,5.0+13.0/64.0},
                           {5.0+29.0/64.0,2.0+53.0/64.0},{5.0+11.0/64.0,5.0+27.0/64.0}};
    const double cd[4]={4.0/64.0,16.0/64.0,28.0/64.0,48.0/64.0};
    const char *cg[4]={"C_ms","C_ms","C_ms","C_tl"};

    const double ft[3][2]={{-4.0+0.5*(2.0+23.0/64.0),-4.0+0.5*(2.0+41.0/64.0)},
                           {-4.0+0.5*(2.0+51.0/64.0),-4.0+0.5*(5.0+ 9.0/64.0)},
                           {-4.0+0.5*(5.0+33.0/64.0),-4.0+0.5*(2.0+57.0/64.0)}};
    const double fd[3]={8.0/64.0,24.0/64.0,48.0/64.0};
    const char *fg[3]={"F_cs","F_bl","F_tl"};

    const double h=GCV01::h;
    int id=0;

    Markers.clear();

    for (int a=0;a<3;a++) for (int is=0;is<2;is++) {
      const int s=(is==0) ? 1 : -1;
      const int t1=(a+1)%3,t2=(a+2)%3;

      for (int n=0;n<4;n++) {
        cMarker m;
        m.id=id; m.group=cg[n]; m.axis=a; m.side=s; m.fine=false;
        m.x[a]=s*(CubeHalfCells+cd[n])*h; m.x[t1]=ct[n][0]*h; m.x[t2]=ct[n][1]*h;
        m.f=1.0+id/64.0;
        Markers.push_back(m);
        id++;
      }

      for (int n=0;n<3;n++) {
        cMarker m;
        m.id=id; m.group=fg[n]; m.axis=a; m.side=s; m.fine=true;
        m.x[a]=s*(CubeHalfCells-fd[n])*h; m.x[t1]=ft[n][0]*h; m.x[t2]=ft[n][1]*h;
        m.f=1.0+id/64.0;
        Markers.push_back(m);
        id++;
      }
    }

    {
      cMarker m;
      m.id=id; m.group="C_far"; m.axis=-1; m.side=0; m.fine=false;
      m.x[0]=(12.0+21.0/64.0)*h; m.x[1]=(-13.0-5.0/64.0)*h; m.x[2]=(10.0+43.0/64.0)*h;
      m.f=1.0+id/64.0;
      Markers.push_back(m);
      id++;
    }

    {
      cMarker m;
      m.id=id; m.group="F_far"; m.axis=-1; m.side=0; m.fine=true;
      m.x[0]=(-1.0-19.0/64.0)*h; m.x[1]=(2.0+13.0/64.0)*h; m.x[2]=(45.0/64.0)*h;
      m.f=1.0+id/64.0;
      Markers.push_back(m);
      id++;
    }
  }

  //--------------------------------------------------------------------------------------------------
  // geometry check: every local real block is coarse (cell h, outside the cube) or fine (cell h/2, inside
  // the cube); 208 coarse + 64 fine real blocks globally; the periodic box is [-24h,24h]^3
  //--------------------------------------------------------------------------------------------------
  void CheckGeometry(int *nLocal,int *nGlobal,int *Level) {
    const double h=GCV01::h,tol=1.0e-12*GCV01::h;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    int lev[2]={-1,-1};

    if ((nCell[0]!=8)||(nCell[1]!=8)||(nCell[2]!=8)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: BlockCells must be 8,8,8");
    if (_AMR_MESH_TYPE_!=_AMR_MESH_TYPE__NON_UNIFORM_) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: the build must use MeshType=non_uniform");

    nLocal[0]=0,nLocal[1]=0;

    for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
      if ((node->Thread!=PIC::ThisThread)||(IsRealBlock(node)==false)) continue;

      double dx[3];
      bool coarse=true,fine=true,inCube=true,outsideCube=false;

      for (int d=0;d<3;d++) {
        dx[d]=(node->xmax[d]-node->xmin[d])/nCell[d];
        if (fabs(dx[d]-h)>tol) coarse=false;
        if (fabs(dx[d]-0.5*h)>tol) fine=false;
        if ((node->xmin[d]<-CubeHalfCells*h-tol)||(node->xmax[d]>CubeHalfCells*h+tol)) inCube=false;
        if ((node->xmax[d]<=-CubeHalfCells*h+tol)||(node->xmin[d]>=CubeHalfCells*h-tol)) outsideCube=true;
        if ((node->xmin[d]<xmin[d]-tol)||(node->xmax[d]>xmax[d]+tol)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a real block lies outside the user box");
      }

      const int iLev=(fine==true) ? 1 : 0;

      if ((coarse==false)&&(fine==false)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a real block has a cell size other than h and h/2");
      if ((coarse==true)&&(outsideCube==false)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a coarse real block overlaps the refined cube");
      if ((fine==true)&&(inCube==false)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a fine real block lies outside the refined cube");

      if (lev[iLev]==-1) lev[iLev]=node->RefinmentLevel;
      else if (lev[iLev]!=node->RefinmentLevel) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: real blocks of the same cell size have different refinement levels");

      nLocal[iLev]++;
    }

    MPI_Allreduce(nLocal,nGlobal,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(lev,Level,2,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    // the same levels on every rank that has blocks of that cell size
    int levMinLocal[2],levMin[2];
    for (int l=0;l<2;l++) levMinLocal[l]=(lev[l]==-1) ? 1000 : lev[l];
    MPI_Allreduce(levMinLocal,levMin,2,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    if ((levMin[0]!=Level[0])||(levMin[1]!=Level[1])) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: the refinement levels differ between ranks");

    if ((nGlobal[0]!=nCoarseRealBlocksExpected)||(nGlobal[1]!=nFineRealBlocksExpected)) {
      char msg[300];
      snprintf(msg,sizeof(msg),"GCV-01-AMR ERROR: %d coarse and %d fine real blocks, expected %d and %d",nGlobal[0],nGlobal[1],nCoarseRealBlocksExpected,nFineRealBlocksExpected);
      exit(__LINE__,__FILE__,msg);
    }

    if (Level[1]!=Level[0]+1) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: the fine level is not the coarse level + 1");

    for (int d=0;d<3;d++) {
      if ((fabs(PIC::BC::ExternalBoundary::Periodic::xminOriginal[d]-xmin[d])>tol)||
          (fabs(PIC::BC::ExternalBoundary::Periodic::L[d]-2.0*HalfBoxCells*h)>tol)) {
        exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: the periodic box differs from [-24h,24h]");
      }
    }
  }

  //--------------------------------------------------------------------------------------------------
  // the affine B at every allocated centre node (both buffers) and E = 0 at every corner node, then the
  // production UpdateData().  The position of a centre node (i,j,k) of a block is xmin + (i+1/2) dx of that
  // block; a centre node object is shared only between blocks of the same refinement level
  // (meshAMRgeneric.h AllocateBlock), where this position is the same.
  //--------------------------------------------------------------------------------------------------
  void SetAffineField() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    const int nCorner=(_TOTAL_BLOCK_CELLS_X_+1)*(_TOTAL_BLOCK_CELLS_Y_+1)*(_TOTAL_BLOCK_CELLS_Z_+1);

    for (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->BranchBottomNodeList;node!=NULL;node=node->nextBranchBottomNode) if (node->block!=NULL) {
      double dx[3];
      for (int d=0;d<3;d++) dx[d]=(node->xmax[d]-node->xmin[d])/nCell[d];

      for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCenterNode *center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (center==NULL) continue;

        const double x[3]={node->xmin[0]+(i+0.5)*dx[0],node->xmin[1]+(j+0.5)*dx[1],node->xmin[2]+(k+0.5)*dx[2]};
        double B[3];
        AffineB(x,B);

        char *offset=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        double *Bcur=(double*)(offset+CurrentBOffset);
        double *Bprev=(double*)(offset+PrevBOffset);

        Bcur[BxOffsetIndex]=B[0],Bcur[ByOffsetIndex]=B[1],Bcur[BzOffsetIndex]=B[2];
        Bprev[BxOffsetIndex]=B[0],Bprev[ByOffsetIndex]=B[1],Bprev[BzOffsetIndex]=B[2];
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

  // After UpdateData(): every real cell (0..7)^3 of every local real block must hold the written value
  // bitwise (else ERROR: the fixture is not the declared one).  The ghost-cell centre nodes are counted
  // (information only): a value that differs from the affine value at the node's position in its own block.
  void VerifyField(long int *nGhostChecked,long int *nGhostDiffer,double *maxGhostRelDiff) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    long int nCheckedLocal=0,nDifferLocal=0;
    double maxRelLocal=0.0;

    for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
      if ((node->Thread!=PIC::ThisThread)||(IsRealBlock(node)==false)) continue;

      double dx[3];
      for (int d=0;d<3;d++) dx[d]=(node->xmax[d]-node->xmin[d])/nCell[d];

      for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        const bool ghost=(i<0)||(j<0)||(k<0)||(i>=nCell[0])||(j>=nCell[1])||(k>=nCell[2]);
        PIC::Mesh::cDataCenterNode *center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));

        if (center==NULL) {
          if (ghost==false) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: missing centre node in a real cell");
          continue;
        }

        const double x[3]={node->xmin[0]+(i+0.5)*dx[0],node->xmin[1]+(j+0.5)*dx[1],node->xmin[2]+(k+0.5)*dx[2]};
        double B[3];
        AffineB(x,B);

        char *offset=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        const double *Bcur=(double*)(offset+CurrentBOffset);
        const double *Bprev=(double*)(offset+PrevBOffset);
        const double Bc[3]={Bcur[BxOffsetIndex],Bcur[ByOffsetIndex],Bcur[BzOffsetIndex]};
        const double Bp[3]={Bprev[BxOffsetIndex],Bprev[ByOffsetIndex],Bprev[BzOffsetIndex]};
        bool same=true;

        for (int d=0;d<3;d++) if ((Bc[d]!=B[d])||(Bp[d]!=B[d])) same=false;

        if (ghost==false) {
          if (same==false) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a real cell does not hold the written affine B after UpdateData()");
        }
        else {
          nCheckedLocal++;

          if (same==false) {
            const double nb=sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);
            nDifferLocal++;
            for (int d=0;d<3;d++) maxRelLocal=std::max(maxRelLocal,fabs(Bc[d]-B[d])/nb);
          }
        }
      }
    }

    MPI_Reduce(&nCheckedLocal,nGhostChecked,1,MPI_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    MPI_Reduce(&nDifferLocal,nGhostDiffer,1,MPI_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    MPI_Reduce(&maxRelLocal,maxGhostRelDiff,1,MPI_DOUBLE,MPI_MAX,0,MPI_GLOBAL_COMMUNICATOR);
  }

  //--------------------------------------------------------------------------------------------------
  // the block and cell of a marker (production mesh search)
  //--------------------------------------------------------------------------------------------------
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *FindMarkerCell(const cMarker &m,int &i,int &j,int &k) {
    double x[3]={m.x[0],m.x[1],m.x[2]};
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->findTreeNode(x);

    if (node==NULL) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a marker lies outside the mesh");
    if (PIC::Mesh::mesh->FindCellIndex(x,i,j,k,node,false)==-1) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: no cell found for a marker");
    if ((i<0)||(j<0)||(k<0)||(i>=_BLOCK_CELLS_X_)||(j>=_BLOCK_CELLS_Y_)||(k>=_BLOCK_CELLS_Z_)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: marker cell index outside the block");

    return node;
  }

  //--------------------------------------------------------------------------------------------------
  // load the markers (README section 19.5) into their blocks on the owning ranks
  //--------------------------------------------------------------------------------------------------
  long int LoadMarkers() {
    namespace PB=PIC::ParticleBuffer;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    long int nLoaded=0;

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    const double mass=picunits::si2no_m(PIC::MolecularData::GetMass(GCV01::eSpec),PIC::Units::Factors);
#else
    const double mass=PIC::MolecularData::GetMass(GCV01::eSpec);
#endif

    for (size_t n=0;n<Markers.size();n++) {
      const cMarker &m=Markers[n];
      int i,j,k;
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=FindMarkerCell(m,i,j,k);

      if (node->Thread!=PIC::ThisThread) continue;
      if (IsRealBlock(node)==false) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a marker lies in a ghost block");

      const double dx=(node->xmax[0]-node->xmin[0])/nCell[0];
      const bool fineBlock=(fabs(dx-0.5*GCV01::h)<=1.0e-12*GCV01::h);
      if (fineBlock!=m.fine) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a marker lies in a block of the unexpected refinement level");

      double X[3]={m.x[0],m.x[1],m.x[2]},v[3]={0.0,0.0,0.0},B[3],f=m.f;
      int spec=GCV01::eSpec;

      AffineB(X,B);
      // v_normal = sqrt(2 mu |B| / m): consistent with mu; it enters only the energy diagnostic of the mover
      const double vperp=sqrt(2.0*GCV01::Mu*sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2])/mass);

      long int ptr=PB::InitiateParticle(X,v,&f,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);
      PB::byte *pd=PB::GetParticleDataPointer(ptr);

      PB::SetVParallel(0.0,pd);
      PB::SetVNormal(vperp,pd);
      PB::SetMagneticMoment(GCV01::Mu,pd);

      double vdrift[3]={0.0,0.0,0.0};
      PIC::GYROKINETIC::SetV_drift(vdrift,pd);

      double xr[3];
      PB::GetX(xr,pd);

      if ((PB::GetIndividualStatWeightCorrection(pd)!=f)||(PB::GetMagneticMoment(pd)!=GCV01::Mu)||
          (xr[0]!=X[0])||(xr[1]!=X[1])||(xr[2]!=X[2])) {
        exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: particle state read-back mismatch");
      }

      // the marker must be the only particle of its cell (one marker per tested cell)
      long int first=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];
      if ((first!=ptr)||(PB::GetNext(ptr)!=-1)) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: a tested cell holds more than one particle");

      nLoaded++;
    }

    return nLoaded;
  }

  // the 8 corner node objects of the marker cells of this rank must all be different (no two tested cells share
  // a corner node, so every dumped corner value contains the contribution of one marker only)
  void CheckCornerDisjoint() {
    std::set<PIC::Mesh::cDataCornerNode*> seen;

    for (size_t n=0;n<Markers.size();n++) {
      int i,j,k;
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=FindMarkerCell(Markers[n],i,j,k);
      if (node->Thread!=PIC::ThisThread) continue;

      for (int iz=0;iz<2;iz++) for (int iy=0;iy<2;iy++) for (int ix=0;ix<2;ix++) {
        PIC::Mesh::cDataCornerNode *corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i+ix,j+iy,k+iz));

        if (corner==NULL) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: missing corner node of a marker cell");
        if (seen.insert(corner).second==false) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: two tested cells share a corner node");
      }
    }
  }

  //--------------------------------------------------------------------------------------------------
  // dump the 8 corners of every local marker cell: marker id, group, rank, refinement level, cell size,
  // cell index, corner offset (ix,iy,iz), corner position, CornerJ[3] and (moments builds) the 10 electron moments
  //--------------------------------------------------------------------------------------------------
  void Dump() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    char fname[4096];

    snprintf(fname,sizeof(fname),"%s/%s.rank%04d.dat",GCV01::OutDir.c_str(),CaseName,PIC::ThisThread);
    FILE *fout=fopen(fname,"w");
    if (fout==NULL) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: cannot open the dump file");

    fprintf(fout,"# GCV-01-AMR corner dump: case=%s rank=%d unit=%s\n",CaseName,PIC::ThisThread,GCV01::UnitMode);
    fprintf(fout,"# columns: marker group rank level dx i j k ix iy iz x y z Jx Jy Jz");
#if _PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ == _PIC_MODE_ON_
    fprintf(fout," Rho RhoUx RhoUy RhoUz RhoUxUx RhoUyUy RhoUzUz RhoUxUy RhoUyUz RhoUxUz");
#endif
    fprintf(fout,"\n");

    for (size_t n=0;n<Markers.size();n++) {
      const cMarker &m=Markers[n];
      int i,j,k;
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=FindMarkerCell(m,i,j,k);
      if (node->Thread!=PIC::ThisThread) continue;

      double dx[3];
      for (int d=0;d<3;d++) dx[d]=(node->xmax[d]-node->xmin[d])/nCell[d];

      for (int iz=0;iz<2;iz++) for (int iy=0;iy<2;iy++) for (int ix=0;ix<2;ix++) {
        PIC::Mesh::cDataCornerNode *corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i+ix,j+iy,k+iz));
        const double x[3]={node->xmin[0]+(i+ix)*dx[0],node->xmin[1]+(j+iy)*dx[1],node->xmin[2]+(k+iz)*dx[2]};

        double *base=(double*)(corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
        double *J=base+JxOffsetIndex;

        fprintf(fout,"%d %s %d %d %.17e %d %d %d %d %d %d %.17e %.17e %.17e %.17e %.17e %.17e",
          m.id,m.group.c_str(),PIC::ThisThread,(int)node->RefinmentLevel,dx[0],i,j,k,ix,iy,iz,x[0],x[1],x[2],J[0],J[1],J[2]);

#if _PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ == _PIC_MODE_ON_
        double *S=base+SpeciesDataIndex[GCV01::eSpec];
        const int idx[10]={Rho_,RhoUx_,RhoUy_,RhoUz_,RhoUxUx_,RhoUyUy_,RhoUzUz_,RhoUxUy_,RhoUyUz_,RhoUxUz_};
        for (int q=0;q<10;q++) fprintf(fout," %.17e",S[idx[q]]);
#endif

        fprintf(fout,"\n");
      }
    }

    fclose(fout);
  }

  //--------------------------------------------------------------------------------------------------
  // fixture description for the oracle (rank 0)
  //--------------------------------------------------------------------------------------------------
  void WriteMeta(long int nBefore,long int nAfter,const int *nBlocks,const int *Level,const std::vector<int> &RealBlocksPerRank,
                 long int nGhostChecked,long int nGhostDiffer,double maxGhostRelDiff,double W0,double TotalEnergy) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    if (PIC::ThisThread!=0) return;

    char fname[4096];
    snprintf(fname,sizeof(fname),"%s/%s.meta.json",GCV01::OutDir.c_str(),CaseName);
    FILE *f=fopen(fname,"w");
    if (f==NULL) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: cannot open the meta file");

    // charge and mass of one electron in the code units of the GC kernel (fixture metadata used only for the
    // a-priori rounding bound of the oracle, README section 19.11) and the SI values
    const double qSI=PIC::MolecularData::GetElectricCharge(GCV01::eSpec),mSI=PIC::MolecularData::GetMass(GCV01::eSpec);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    const double qCode=picunits::si2no_q(qSI,PIC::Units::Factors),mCode=picunits::si2no_m(mSI,PIC::Units::Factors);
#else
    const double qCode=qSI,mCode=mSI;
#endif

    fprintf(f,"{\n");
    fprintf(f,"  \"test\": \"GCV-01\",\n  \"part\": \"AMR-interface case (README section 19)\",\n  \"case\": \"%s\",\n  \"unit_mode\": \"%s\",\n",CaseName,GCV01::UnitMode);
    fprintf(f,"  \"moments_on_corner\": %s,\n",(_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_==_PIC_MODE_ON_) ? "true" : "false");
    fprintf(f,"  \"light_speed_code\": %.17e,\n  \"length_conv\": %.17e,\n  \"B_conv\": %.17e,\n  \"mass_conv\": %.17e,\n  \"charge_conv\": %.17e,\n",
      LightSpeed,length_conv,B_conv,mass_conv,charge_conv);
    fprintf(f,"  \"h\": %.17e,\n  \"half_box_cells\": %.17e,\n  \"cube_half_cells\": %.17e,\n  \"fine_request_half_cells\": %.17e,\n",
      GCV01::h,HalfBoxCells,CubeHalfCells,FineRequestHalfCells);
    fprintf(f,"  \"n_real_blocks_coarse\": %d,\n  \"n_real_blocks_fine\": %d,\n  \"refinement_level_coarse\": %d,\n  \"refinement_level_fine\": %d,\n",
      nBlocks[0],nBlocks[1],Level[0],Level[1]);
    fprintf(f,"  \"W0_global_weight\": %.17e,\n  \"mu\": %.17e,\n  \"B0\": %.17e,\n  \"n0\": %.17e,\n  \"dt\": %.17e,\n",W0,GCV01::Mu,GCV01::B0,GCV01::N0,GCV01::Dt);
    fprintf(f,"  \"b0\": [%.17e, %.17e, %.17e],\n",b0[0],b0[1],b0[2]);
    fprintf(f,"  \"G\": [[%.17e, %.17e, %.17e], [%.17e, %.17e, %.17e], [%.17e, %.17e, %.17e]],\n",
      G[0][0],G[0][1],G[0][2],G[1][0],G[1][1],G[1][2],G[2][0],G[2][1],G[2][2]);
    fprintf(f,"  \"electron_charge_SI_C\": %.17e,\n  \"electron_mass_SI_kg\": %.17e,\n  \"electron_charge_code\": %.17e,\n  \"electron_mass_code\": %.17e,\n",qSI,mSI,qCode,mCode);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    fprintf(f,"  \"norm_scales_SI\": {\"length_m\": %.17e, \"speed_mps\": %.17e, \"mass_kg\": %.17e},\n",GCV01::NormLengthSI,GCV01::NormSpeedSI,GCV01::NormMassSI);
#endif
    fprintf(f,"  \"polarization_enabled\": %s,\n",PIC::GYROKINETIC::Implicit::PolarizationEnabled ? "true" : "false");
    fprintf(f,"  \"markers\": [\n");
    for (size_t n=0;n<Markers.size();n++) {
      const cMarker &m=Markers[n];
      fprintf(f,"    {\"id\": %d, \"group\": \"%s\", \"axis\": %d, \"side\": %d, \"fine\": %s, \"x\": [%.17e, %.17e, %.17e], \"f\": %.17e}%s\n",
        m.id,m.group.c_str(),m.axis,m.side,m.fine ? "true" : "false",m.x[0],m.x[1],m.x[2],m.f,(n+1<Markers.size()) ? "," : "");
    }
    fprintf(f,"  ],\n");
    fprintf(f,"  \"n_markers_expected\": %ld,\n  \"n_markers_before_exchange\": %ld,\n  \"n_markers_after_exchange\": %ld,\n",(long)Markers.size(),nBefore,nAfter);
    fprintf(f,"  \"total_particle_energy_code\": %.17e,\n",TotalEnergy);
    fprintf(f,"  \"ghost_center_nodes_checked_information\": %ld,\n  \"ghost_center_nodes_differing_information\": %ld,\n  \"ghost_center_nodes_max_rel_diff_information\": %.17e,\n",
      nGhostChecked,nGhostDiffer,maxGhostRelDiff);
    fprintf(f,"  \"n_ranks\": %d,\n  \"real_blocks_per_rank\": [",PIC::nTotalThreads);
    for (size_t r=0;r<RealBlocksPerRank.size();r++) fprintf(f,"%s%d",(r==0) ? "" : ", ",RealBlocksPerRank[r]);
    fprintf(f,"],\n");
    fprintf(f,"  \"electron_spec\": %d,\n  \"electron_is_gc_species\": %s,\n",GCV01::eSpec,PIC::GYROKINETIC::IsGuidingCenterSpecies(GCV01::eSpec) ? "true" : "false");
    fprintf(f,"  \"macros\": {\"_AMR_MESH_TYPE_\": %d, \"_PIC_GYROKINETIC_MODEL_MODE_\": %d, \"_USE_MAGNETIC_MOMENT_\": %d, \"_USE_PARTICLE_V_PARALLEL_NORM_\": %d, \"_PIC_FIELD_SOLVER_B_MODE_\": %d, \"_AVX_INSTRUCTIONS_USAGE_MODE_\": %d, \"_COMPILATION_MODE_\": %d, \"_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_\": %d, \"_PIC_BC__PERIODIC_MODE_\": %d, \"_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_\": %d, \"_PIC_DEBUGGER_MODE_\": %d, \"_GHOST_CELLS_X_\": %d},\n",
      _AMR_MESH_TYPE_,_PIC_GYROKINETIC_MODEL_MODE_,_USE_MAGNETIC_MOMENT_,_USE_PARTICLE_V_PARALLEL_NORM_,_PIC_FIELD_SOLVER_B_MODE_,_AVX_INSTRUCTIONS_USAGE_MODE_,_COMPILATION_MODE_,_PIC_UPDATE_JMASS_MATRIX__MPI_MULTITHREAD_,_PIC_BC__PERIODIC_MODE_,_PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_,_PIC_DEBUGGER_MODE_,_GHOST_CELLS_X_);
    fprintf(f,"  \"probe_field_matrix\": %s,\n",ProbeFieldMatrix ? "true" : "false");
    fprintf(f,"  \"rnd_seed\": 100,\n  \"driver_status\": \"complete\"\n}\n");
    fclose(f);
  }

  //--------------------------------------------------------------------------------------------------
  // the AMR-interface case (called by main() after the production mesh, species and periodic BC set-up)
  //--------------------------------------------------------------------------------------------------
  void Run(int argc,char **argv) {
    for (int i=1;i<argc;i++) if (strcmp(argv[i],"-probe-field-matrix")==0) ProbeFieldMatrix=true;

    // global species weight: one marker represents W0 = n0 h^3 physical particles before f_p
    const double W0=GCV01::N0*GCV01::h*GCV01::h*GCV01::h;
    for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,W0);

    PIC::DomainBlockDecomposition::UpdateBlockTable();
    PIC::BC::ExternalBoundary::UpdateData();

    PIC::FieldSolver::Electromagnetic::ECSIM::SetIC=SetIC;
    PIC::FieldSolver::Electromagnetic::ECSIM::Init_IC();
    PIC::BC::ExternalBoundary::UpdateData();

    int nLocal[2],nGlobal[2],Level[2];
    CheckGeometry(nLocal,nGlobal,Level);

    int nRealLocal=nLocal[0]+nLocal[1];
    std::vector<int> RealBlocksPerRank(PIC::nTotalThreads,0);
    MPI_Gather(&nRealLocal,1,MPI_INT,RealBlocksPerRank.data(),1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);

    if (PIC::ThisThread==0) {
      printf("GCV-01-AMR: unit=%s ranks=%d real blocks: coarse=%d (level %d) fine=%d (level %d) LightSpeed=%.17e W0=%.17e\n",
        GCV01::UnitMode,PIC::nTotalThreads,nGlobal[0],Level[0],nGlobal[1],Level[1],PIC::FieldSolver::Electromagnetic::ECSIM::LightSpeed,W0);
      printf("GCV-01-AMR: ECSIM::Init (in PIC::Init_AfterParser) and ECSIM::Init_IC completed on the AMR mesh\n");
      fflush(stdout);
    }

    BuildMarkerTable();

    CleanParticles();
    if (GlobalParticleNumber()!=0) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: particles left after cleaning");

    SetAffineField();

    long int nGhostChecked=0,nGhostDiffer=0;
    double maxGhostRelDiff=0.0;
    VerifyField(&nGhostChecked,&nGhostDiffer,&maxGhostRelDiff);

    LoadMarkers();

    const long int nExpected=(long)Markers.size();
    long int nBefore=GlobalParticleNumber();
    if (nBefore!=nExpected) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: marker count mismatch after loading");

    // production order (pic_time_step.cpp): periodic particle exchange, then the J/mass-matrix deposit
    PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();

    long int nAfter=GlobalParticleNumber();
    if (nAfter!=nExpected) exit(__LINE__,__FILE__,"GCV-01-AMR ERROR: marker count mismatch after the periodic exchange");

    CheckCornerDisjoint();

    // the deposit-only verification opts in to the experimental GC + ECSIM coupling (README section 17)
    PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling=true;
    PIC::FieldSolver::Electromagnetic::ECSIM::UpdateJMassMatrix();

    // the GC energy diagnostic sum of this call (valid on rank 0 after the reduction in UpdateJMassMatrix)
    const double TotalEnergy=TotalParticleEnergy;

    Dump();
    WriteMeta(nBefore,nAfter,nGlobal,Level,RealBlocksPerRank,nGhostChecked,nGhostDiffer,maxGhostRelDiff,W0,TotalEnergy);

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      printf("GCV-01-AMR: case %s done (markers=%ld, ghost centre nodes differing from the affine value: %ld of %ld)\n",CaseName,nAfter,nGhostDiffer,nGhostChecked);
      fflush(stdout);
    }

    if (ProbeFieldMatrix==true) {
      // information only (README section 19.13): does the production field-matrix build return on this mesh?
      // A return is NOT a verification of the ECSIM field operator at a refinement jump.
      if (PIC::ThisThread==0) {
        printf("GCV-01-AMR probe: calling ECSIM::BuildMatrix() on the AMR mesh\n");
        fflush(stdout);
      }

      MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
      const double t0=MPI_Wtime();
      PIC::FieldSolver::Electromagnetic::ECSIM::BuildMatrix();
      MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

      if (PIC::ThisThread==0) {
        printf("GCV-01-AMR probe: ECSIM::BuildMatrix() returned after %.1f s (no claim about the AMR field operator)\n",MPI_Wtime()-t0);
        fflush(stdout);
      }
    }

    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) printf("GCV-01-AMR: driver finished\n");
  }
}

#endif
