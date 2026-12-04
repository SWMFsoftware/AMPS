#include "spatial_filter.h"
#include "../gyro/gc_bm_stencil.h"
#include "Exosphere.dfn" // compiled target geometry used by both particle movers

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <unordered_map>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter {

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _MESH_DIMENSION_ == 3
namespace {

using Block = cTreeNodeAMR<Mesh::cDataBlockAMR>;
using Point = std::array<int,3>;
using Field = std::vector<double>;
constexpr Point blockCells{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
// The mass buffer and MassMatrixOffsetTable index the offsets in [0,-1,+1] order.
constexpr std::array<int,3> massOffset{0,-1,1};

bool enabled=false;
int guardCells=0;
const Library::Entry* activeEntry=nullptr;
Axis activeAxis=Axis::None;
bool hasBox=false;
std::array<double,3> boxMin{},boxMax{};
constexpr bool periodic=_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_;
bool haveMesh=false;
bool historiesReady=false;
unsigned long meshVersion=0;
Point shape{};
std::array<double,3> lower{}, width{};
int points=0;

struct OwnedPoint {
  Point coordinate;
  int index;
  const char* electric;
  const char* magnetic;
  std::array<int,27> massColumns;
  std::array<const char*,27> highFaceColumns;
};

std::vector<OwnedPoint> ownedPoints;
std::unordered_map<const char*,int> vertexIndex, centerIndex;
std::vector<int> solverOwnedPoint;
Field currentElectric, thetaElectric, depositElectric, currentMagnetic, previousMagnetic;
Field rhsCurrent, rawMidpointCurrent, visibleMidpointCurrent, massDiagonal;
// Reused by the serialized ECSIM matvec and the step preparation. Particle
// threads only read the immutable, separately stored filtered histories.
Field workIn, workBinomial, workPass, workInner, workMass, workOut;
Field rawMass, rawMagnetization, magnetizationDelta;

using Library::Graph;
Library::Sphere body;
bool GeometryGraph() { return activeEntry && activeEntry->buildGraph; }
bool UsesGraph() { return guardCells || GeometryGraph(); }
Graph electricLinks, magneticLinks;

[[noreturn]] void Fail(const char* message) {
  exit(__LINE__,__FILE__,message);
  std::abort();
}

int Wrap(int index,int count) {
  const int remainder=index%count;
  return remainder<0 ? remainder+count : remainder;
}

int Index(const Point& p) {
  if (!periodic) {
    for (int d=0;d<3;++d) if (p[d]<0 || p[d]>=shape[d]) return -1;
    return p[0]+shape[0]*(p[1]+shape[1]*p[2]);
  }
  return Wrap(p[0],shape[0])+shape[0]*(Wrap(p[1],shape[1])+shape[1]*Wrap(p[2],shape[2]));
}

int IndexOf(const std::unordered_map<const char*,int>& table,const char* address) {
  const auto p=table.find(address);
  if (p==table.end()) Fail("ECSIM compact filter: field pointer has no canonical periodic index");
  return p->second;
}

int AlignedIndex(double x,int axis) {
  const double index=(x-lower[axis])/width[axis];
  const double rounded=std::round(index);
  const double error=32*std::numeric_limits<double>::epsilon()
      *(std::abs(x)+std::abs(lower[axis])+width[axis])/width[axis];
  if (!std::isfinite(index) || error>=0.125 || std::abs(index-rounded)>error ||
      rounded<=std::numeric_limits<int>::min() || rounded>=std::numeric_limits<int>::max())
    Fail("ECSIM compact filter: block face is not aligned to the uniform physical lattice");
  return static_cast<int>(rounded);
}

Point Origin(const Block* node) {
  Point origin{};
  for (int d=0;d<3;++d) {
    origin[d]=AlignedIndex(node->xmin[d],d);
    if (AlignedIndex(node->xmax[d],d)-origin[d]!=blockCells[d])
      Fail("ECSIM compact filter: every allocated block must have the same cell width");
  }
  return origin;
}

bool IsPhysical(const Block* node) {
  if (!periodic) return true;
  for (int d=0;d<3;++d) {
    const double middle=node->xmin[d]+0.5*(node->xmax[d]-node->xmin[d]);
    if (middle<=lower[d] || middle>=BC::ExternalBoundary::Periodic::xmaxOriginal[d]) return false;
  }
  return true;
}

Graph MakeInteriorGraph(double staggering) {
  // S=I-L, where L is the weighted graph Laplacian. Keep a binomial
  // edge only when BOTH endpoints are in the plasma interior, returning
  // its original weight to the diagonal when removed. S is symmetric and
  // preserves constants. Removing edges adds a PSD matrix to the original
  // binomial S, so 0<=S<=I. F=2S-S^2 is also symmetric and contractive.
  // Uniform cell volume gives F^dagger=F. The centre and corner graphs
  // use their actual locations and have independent masks and adjoints.
  auto active=[&](const Point& position) {
    bool inBox=hasBox;
    for (int d=0;d<3;++d) {
      const double coordinate=position[d]+staggering;
      if (coordinate<=guardCells || coordinate>=shape[d]-guardCells) return false;
      const double x=lower[d]+width[d]*coordinate;
      inBox=inBox && x>=boxMin[d]-guardCells*width[d] && x<=boxMax[d]+guardCells*width[d];
    }
    return !inBox;
  };
  Graph graph(points);
  for (int k=0;k<shape[2];++k) for (int j=0;j<shape[1];++j) for (int i=0;i<shape[0];++i) {
    if (!active({i,j,k})) continue;
    auto& row=graph[Index({i,j,k})];
    for (int dz=-1;dz<=1;++dz) for (int dy=-1;dy<=1;++dy) for (int dx=-1;dx<=1;++dx) {
      if (dx==0 && dy==0 && dz==0) continue;
      const Point q{i+dx,j+dy,k+dz};
      if (!active(q)) continue;
      const double weight=(dx==0 ? .5 : .25)*(dy==0 ? .5 : .25)*(dz==0 ? .5 : .25);
      row.push_back({Index(q),weight});
    }
  }
  return graph;
}

void AddAlias(std::unordered_map<const char*,int>& table,const char* address,int index) {
  const auto [position,inserted]=table.emplace(address,index);
  if (!inserted && position->second!=index)
    Fail("ECSIM compact filter: two canonical sites share a field address");
}

void IndexBlock(Block* node) {
  if (!node || !node->block) return;
  const Point origin=Origin(node);
  for (int k=-_GHOST_CELLS_Z_;k<=blockCells[2]+_GHOST_CELLS_Z_;++k)
    for (int j=-_GHOST_CELLS_Y_;j<=blockCells[1]+_GHOST_CELLS_Y_;++j)
      for (int i=-_GHOST_CELLS_X_;i<=blockCells[0]+_GHOST_CELLS_X_;++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (corner) AddAlias(vertexIndex,corner->GetAssociatedDataBufferPointer(),
            Index({origin[0]+i,origin[1]+j,origin[2]+k}));
        if (i==blockCells[0]+_GHOST_CELLS_X_ || j==blockCells[1]+_GHOST_CELLS_Y_ ||
            k==blockCells[2]+_GHOST_CELLS_Z_) continue;
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (center) AddAlias(centerIndex,center->GetAssociatedDataBufferPointer(),
            Index({origin[0]+i,origin[1]+j,origin[2]+k}));
      }
}

void IndexAllocatedTree(Block* node) {
  if (!node) return;
  if (node->lastBranchFlag()==_BOTTOM_BRANCH_TREE_) IndexBlock(node);
  else for (int i=0;i<8;++i) IndexAllocatedTree(node->downNode[i]);
}

// The stored geometry and the particle contact calculation must describe
// the same stationary sphere. Particle-only boundaries on a filled Maxwell
// lattice are supported. An excised electromagnetic mesh has different row
// volumes and constraint maps, for which these adjoints are not defined.
Library::Sphere RegisteredSphere() {
  Library::Sphere result;
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  const auto& list=Mesh::mesh->InternalBoundaryList;
  if (!list.empty()) {
    const auto& desc=list.front();
    if (list.size()!=1 || desc.BondaryType!=_INTERNAL_BOUNDARY_TYPE_SPHERE_ || !desc.BoundaryElement)
      Fail("ECSIM bounded-body filter requires a single registered spherical surface or an empty box");
    const auto* surface=static_cast<const cInternalSphericalData*>(desc.BoundaryElement);
    std::copy_n(surface->OriginPosition,3,result.center.begin());
    result.radius=surface->Radius;
    if (!surface->ParticleSphereInteraction)
      Fail("ECSIM bounded-body filter: registered sphere is missing its particle interaction callback");
    if (!std::isfinite(result.radius) || result.radius<=0 ||
        !std::all_of(result.center.begin(),result.center.end(),[](double v){return std::isfinite(v);}))
      Fail("ECSIM bounded-body filter: invalid registered sphere");
  }
#if _TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_
  // Fixed-target mover builds use the origin and the compiled target
  // radius for contact, even when a different descriptor is registered.
  if (result.radius!=_RADIUS_(_TARGET_) || result.center!=Library::Position{})
    Fail("ECSIM bounded-body filter: registered geometry must equal the mover's compiled target");
#endif
#endif
  return result;
}

void CheckMesh() {
  if (meshVersion!=Mesh::mesh->nMeshModificationCounter)
    Fail("ECSIM compact filter: mesh topology or ownership changed during the fixed-grid pilot");
  if (DoDivECorrection || corrCoeff!=0.0 || theta!=0.5)
    Fail("ECSIM compact filter: requires midpoint ECSIM with both Gauss corrections off");
  if (GeometryGraph() && haveMesh) {
    const auto current=RegisteredSphere();
    if (current.center!=body.center || current.radius!=body.radius)
      Fail("ECSIM bounded-body filter: registered sphere changed after graph construction");
  }
  if (!periodic) {
    const auto& faces=Electromagnetic::DomainBC.face;
    if (!std::all_of(faces,faces+6,[](int type) { return type==Mesh::BCTypeDirichlet; }) ||
        setE_curr_BC || setE_half_BC || setB_center_BC || setB_corner_BC)
      Fail("ECSIM interior filter: bounded pilot requires static Dirichlet fields without external callbacks");
  }
}

void InitMesh() {
  auto* mesh=Mesh::mesh;
  meshVersion=mesh->nMeshModificationCounter;
  CheckMesh();
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  if (!GeometryGraph() && !mesh->InternalBoundaryList.empty())
    Fail("ECSIM compact filter: real internal boundaries are outside this pilot");
#endif
#if _AMR__CUT_CELL__MODE_ == _AMR__CUT_CELL__MODE__ON_
  if (CutCell::nBoundaryTriangleFaces!=0)
    Fail("ECSIM compact filter: cut-cell surfaces are outside this pilot");
#endif
  double middle[3];
  for (int d=0;d<3;++d) {
    lower[d]=periodic ? BC::ExternalBoundary::Periodic::xminOriginal[d] : mesh->rootTree->xmin[d];
    const double upper=periodic ? BC::ExternalBoundary::Periodic::xmaxOriginal[d] : mesh->rootTree->xmax[d];
    middle[d]=lower[d]+0.5*(upper-lower[d]);
  }
  const Block* reference=mesh->findTreeNode(middle);
  if (!reference) Fail("ECSIM compact filter: physical reference block is unavailable");
  std::size_t count=1;
  for (int d=0;d<3;++d) {
    const double rootSpan=mesh->rootTree->xmax[d]-mesh->rootTree->xmin[d];
    width[d]=std::ldexp(rootSpan,-reference->RefinmentLevel)/blockCells[d];
    if (!std::isfinite(width[d]) || width[d]<=0)
      Fail("ECSIM compact filter: cell width must be finite and positive");
    shape[d]=AlignedIndex(periodic ? BC::ExternalBoundary::Periodic::xmaxOriginal[d] : mesh->rootTree->xmax[d],d);
    // Distinct radius-two taps and a complete periodic lattice are needed
    // for the diagonal contraction below.
    if (shape[d]<5 || shape[d]%blockCells[d]!=0 ||
        count>static_cast<std::size_t>(std::numeric_limits<int>::max()/9/shape[d]))
      Fail("ECSIM compact filter: physical shape is incomplete or exceeds the MPI count limit");
    count*=shape[d];
  }
  points=static_cast<int>(count);
  IndexAllocatedTree(mesh->rootTree);

  // [0,N) per block gives one physical centre and one lower corner per cell.
  // Exclude replicated and image blocks before collecting vector values.
  std::vector<int> multiplicity(points,0);
  for (int ib=0;ib<DomainBlockDecomposition::nLocalBlocks;++ib) {
    auto* node=DomainBlockDecomposition::BlockTable[ib];
    if (!IsPhysical(node)) continue;
    if (!node->block || node->Thread!=ThisThread)
      Fail("ECSIM compact filter: a physical block has no owner storage");
    const Point origin=Origin(node);
    for (int d=0;d<3;++d) if (origin[d]<0 || origin[d]+blockCells[d]>shape[d])
      Fail("ECSIM compact filter: physical owner block crosses the canonical boundary");
    for (int k=0;k<blockCells[2];++k) for (int j=0;j<blockCells[1];++j)
      for (int i=0;i<blockCells[0];++i) {
        const Point p{origin[0]+i,origin[1]+j,origin[2]+k};
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (!corner || !center) Fail("ECSIM compact filter: missing physical field storage");
        OwnedPoint point{p,Index(p),corner->GetAssociatedDataBufferPointer(),
            center->GetAssociatedDataBufferPointer(),{}, {}};
        if (IndexOf(vertexIndex,point.electric)!=point.index || IndexOf(centerIndex,point.magnetic)!=point.index)
          Fail("ECSIM compact filter: field owner differs from its canonical index");
        for (int z=0;z<3;++z) for (int y=0;y<3;++y) for (int x=0;x<3;++x) {
          const int slot=x+3*y+9*z;
          const Point q{p[0]+massOffset[x],p[1]+massOffset[y],p[2]+massOffset[z]};
          point.massColumns[slot]=Index(q);
          if (!periodic && point.massColumns[slot]<0 && q[0]>=0 && q[1]>=0 && q[2]>=0) {
            auto* face=node->block->GetCornerNode(_getCornerNodeLocalNumber(
                i+massOffset[x],j+massOffset[y],k+massOffset[z]));
            if (!face) Fail("ECSIM interior filter: missing physical high-face electric column");
            point.highFaceColumns[slot]=face->GetAssociatedDataBufferPointer();
          }
        }
        ++multiplicity[point.index];
        ownedPoints.push_back(point);
      }
  }
  MPI_Allreduce(MPI_IN_PLACE,multiplicity.data(),points,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (std::any_of(multiplicity.begin(),multiplicity.end(),[](int n){return n!=1;}))
    Fail("ECSIM compact filter: canonical physical sites require exactly one owner");
  workIn.resize(3*points);
  workBinomial.resize(3*points);
  workPass.resize(3*points);
  workInner.resize(3*points);
  workMass.resize(3*points);
  workOut.resize(3*points);
  if (GeometryGraph()) {
    body=RegisteredSphere();
    double local[4]={body.center[0],body.center[1],body.center[2],body.radius},lo[4],hi[4];
    MPI_Allreduce(local,lo,4,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(local,hi,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if (!std::equal(lo,lo+4,hi)) Fail("ECSIM bounded-body filter: ranks disagree on the registered sphere");
    electricLinks=activeEntry->buildGraph(shape,lower,width,0,body);
    magneticLinks=activeEntry->buildGraph(shape,lower,width,0.5,body);
  }
  if (guardCells) {
    electricLinks=MakeInteriorGraph(0);
    magneticLinks=MakeInteriorGraph(0.5);
  }
  if (UsesGraph()) {
    const auto empty=[](const Graph& graph) {
      return std::all_of(graph.begin(),graph.end(),[](const auto& row) { return row.empty(); });
    };
    if (empty(electricLinks) || empty(magneticLinks))
      Fail("ECSIM interior filter: the protection bands leave no active edges");
  }
  if (IsInteriorMatched()) rawMass.resize(3*points);
  haveMesh=true;
}

void Collect(Field& values) {
  // This small-grid reference implementation replicates a scratch vector
  // of canonical field values on each rank. Only numeric vector components
  // are communicated. Particle records, full cell data, Maxwell state and
  // local sparse rows stay with their original owners.
  if (nTotalThreads>1)
    MPI_Allreduce(MPI_IN_PLACE,values.data(),static_cast<int>(values.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
}

void ApplyGraph(const Graph& graph,const Field& input,Field& output) {
  for (int n=0;n<points;++n) for (int d=0;d<3;++d) {
    const double base=input[3*n+d];
    double correction=0;
    for (const auto& link:graph[n]) correction+=link.weight*(input[3*link.target+d]-base);
    output[3*n+d]=base+correction;
  }
}

void Filter(const Field& input,Field& output,bool magnetic=false) {
  if (UsesGraph()) {
    // Difference form makes a constant field and every protected degree
    // of freedom exact fixed points, also in floating point.
    const auto& graph=magnetic ? magneticLinks : electricLinks;
    ApplyGraph(graph,input,workBinomial);
    ApplyGraph(graph,workBinomial,workPass);
    for (int i=0;i<3*points;++i) output[i]=workBinomial[i]+(workBinomial[i]-workPass[i]);
    return;
  }
  // The linked ECSIM solver owns geometry, MPI reductions and field levels.
  // The library kernel acts only on the canonical numeric vectors. Freeze
  // the same entry for the entire run so gather, mass and scatter agree.
  activeEntry->apply(shape,activeAxis,input,output,workBinomial,workPass);
}

const double* ElectricData(const OwnedPoint& point,int offset) {
  return reinterpret_cast<const double*>(point.electric+CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+offset);
}

void ReadField(Field& destination,bool magnetic,int offset) {
  destination.assign(3*points,0.0);
  for (const auto& point:ownedPoints) {
    const double* value=magnetic
        ? reinterpret_cast<const double*>(point.magnetic+CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+offset)
        : ElectricData(point,offset);
    std::copy_n(value,3,destination.data()+3*point.index);
  }
  Collect(destination);
}

void CollectField(Field& destination,bool magnetic,int offset) {
  ReadField(workIn,magnetic,offset);
  destination.resize(workIn.size());
  Filter(workIn,destination,magnetic);
}

void RefreshHistories() {
  CollectField(currentElectric,false,CurrentEOffset);
  CollectField(currentMagnetic,true,CurrentBOffset);
  CollectField(previousMagnetic,true,PrevBOffset);
  historiesReady=true;
}

void MassAction(const Field& filteredInput,Field& output,bool addExplicitCurrent,int readHighFaceOffset=-1) {
  std::fill(output.begin(),output.end(),0.0);
  for (const auto& point:ownedPoints) {
    const double* data=ElectricData(point,0);
    double* value=output.data()+3*point.index;
    for (int p=0;p<3;++p) {
      double sum=addExplicitCurrent ? data[JxOffsetIndex+p] : 0.0;
      for (int n=0;n<27;++n) {
        const int column=point.massColumns[n];
        // The matvec and RHS only need the correction. The mask's one-cell
        // mass reach cannot touch rows using high-face columns, so those
        // missing scratch values cancel. The midpoint current diagnostic
        // includes the full local mass response and uses prescribed E on
        // those high faces. There are no particle columns beyond the box.
        if (column>=0) {
          for (int q=0;q<3;++q)
            sum+=data[MassMatrixOffsetIndex+MassMatrixOffsetTable[p][27*q+n]]*filteredInput[3*column+q];
        }
        else if (!periodic && readHighFaceOffset>=0 && point.highFaceColumns[n]) {
          const auto* value=reinterpret_cast<const double*>(point.highFaceColumns[n]
              +CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+readHighFaceOffset);
          for (int q=0;q<3;++q)
            sum+=data[MassMatrixOffsetIndex+MassMatrixOffsetTable[p][27*q+n]]*(E_conv*value[q]);
        }
      }
      value[p]=sum;
    }
  }
  Collect(output);
}

void SetSolverOrder() {
  const int rows=Solver->MatrixRowTableLength;
  if (rows!=3*static_cast<int>(ownedPoints.size()))
    Fail("ECSIM compact filter: Maxwell rows do not match physical corner ownership");
  solverOwnedPoint.assign(rows/3,-1);
  std::unordered_map<const char*,int> physicalCorner;
  physicalCorner.reserve(ownedPoints.size());
  for (int n=0;n<static_cast<int>(ownedPoints.size());++n) physicalCorner.emplace(ownedPoints[n].electric,n);
  for (int rowIndex=0;rowIndex<rows;++rowIndex) {
    const auto* row=Solver->MatrixRowTable[rowIndex];
    if (!row->CornerNode || row->iVar!=rowIndex%3 ||
        row->CornerNode->LinearSolverUnknownVectorIndex!=rowIndex/3)
      Fail("ECSIM compact filter: matrix rows are not physical owner component triplets");
    const auto found=physicalCorner.find(row->CornerNode->GetAssociatedDataBufferPointer());
    if (found==physicalCorner.end())
      Fail("ECSIM compact filter: matrix row owner has no canonical corner");
    solverOwnedPoint[rowIndex/3]=found->second;
  }
}

double Tap(const Point& offset) {
  constexpr std::array<double,5> one{0,0.25,0.5,0.25,0};
  constexpr std::array<double,5> two{0.0625,0.25,0.375,0.25,0.0625};
  double s=1,t=1;
  for (int d=0;d<3;++d) {
    const int delta=Wrap(offset[d]+2,shape[d])-2;
    if (delta>2) return 0.0;
    s*=one[delta+2];
    t*=two[delta+2];
  }
  return 2*s-t;
}

void BuildDiagonal() {
  // For each deposited mass row q and column r=q+d, contract its whole
  // nonsymmetric 3x3 block onto g=q+offset using F(q-g)*F(r-g).
  // The MPI sum consumes each M(q,r) once, even across a periodic seam.
  struct TapPair { Point offset; double weight; };
  std::array<std::vector<TapPair>,27> pairs;
  for (int z=0;z<3;++z) for (int y=0;y<3;++y) for (int x=0;x<3;++x)
    for (int k=-2;k<=2;++k) for (int j=-2;j<=2;++j) for (int i=-2;i<=2;++i) {
      const double weight=Tap({i,j,k})*Tap({i-massOffset[x],j-massOffset[y],k-massOffset[z]});
      if (weight!=0.0) pairs[x+3*y+9*z].push_back({{i,j,k},weight});
    }
  massDiagonal.assign(9*points,0.0);
  for (const auto& point:ownedPoints) {
    const double* mass=ElectricData(point,0)+MassMatrixOffsetIndex;
    for (int n=0;n<27;++n) {
      double block[9];
      for (int p=0;p<3;++p) for (int q=0;q<3;++q)
        block[3*p+q]=mass[MassMatrixOffsetTable[p][27*q+n]];
      for (const auto& pair:pairs[n]) {
        const auto& x=point.coordinate;
        const auto& d=pair.offset;
        double* diagonal=massDiagonal.data()+9*Index({x[0]+d[0],x[1]+d[1],x[2]+d[2]});
        for (int entry=0;entry<9;++entry) diagonal[entry]+=pair.weight*block[entry];
      }
    }
  }
  Collect(massDiagonal);
}
}

static void Enable() {
  if (_PIC_FIELD_SOLVER_MODE_!=_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ ||
      _PIC_GC_BM_PAIR_MODE_!=_PIC_GC_BM_PAIR_MODE__S2_CENTRE_ ||
      _PIC_COUPLER_MODE_!=_PIC_COUPLER_MODE__OFF_ ||
      _SIMULATION_TIME_STEP_MODE_!=_SINGLE_GLOBAL_TIME_STEP_ ||
      _PIC_ECSIM_MODE_!=_PIC_ECSIM_MODE_NEW_ || _CUDA_MODE_!=_OFF_ ||
      _PIC_FIELD_SOLVER_B_MODE_!=_PIC_FIELD_SOLVER_B_CENTER_BASED_ ||
      _AVX_INSTRUCTIONS_USAGE_MODE_!=_AVX_INSTRUCTIONS_USAGE_MODE__OFF_)
    Fail("ECSIM compact filter: requires standalone CPU non-AVX NEW ECSIM and S2-centre GC coupling");
  CheckEnableStage();
  bool haveGc=false,haveFullOrbit=false;
  for (int s=0;s<nTotalSpecies;++s) {
    if (GYROKINETIC::IsGuidingCenterSpecies(s)) haveGc=true;
    else haveFullOrbit=true;
  }
  if (!haveGc || !haveFullOrbit)
    Fail("ECSIM compact filter: the combined pilot requires guiding-centre and full-orbit species");
  enabled=true;
}

static void Install(const Library::Entry& entry,Settings selection) {
  if (enabled) Fail("ECSIM spatial filter: cannot change an active filter");
  if (entry.kind==Kind::Off) return;
  if (entry.buildGraph && periodic)
    Fail("ECSIM bounded-body filter requires non-periodic physical boundary rows");
  if (!entry.buildGraph && !periodic)
    Fail("ECSIM spatial filter: the requested filter requires a physically periodic build");
  Enable();
  activeEntry=&entry;
  activeAxis=selection.axis;
}

void EnableInteriorMatched(int cells,const double* minimum,const double* maximum) {
  // The unit-width binomial edges are clipped by the mask, and applying
  // the graph twice still cannot cross an excluded site. Three full cells
  // leave room for the external CIC/S2 gather support, the transpose curl
  // and the one-cell extension of the native particle mass matrix.
  if (enabled || cells<3 || (minimum==nullptr)!=(maximum==nullptr))
    Fail("ECSIM interior filter: requires a fresh run and a guard of at least three cells");
  hasBox=minimum!=nullptr;
  if (hasBox) for (int d=0;d<3;++d) {
    if (!std::isfinite(minimum[d]) || !std::isfinite(maximum[d]) || minimum[d]>=maximum[d])
      Fail("ECSIM interior filter: invalid stationary exclusion box");
    boxMin[d]=minimum[d]; boxMax[d]=maximum[d];
  }
  guardCells=cells;
  Enable();
}

// Registered filters carry an entry name. The original interior-mask API
// sets enabled without installing an entry. Reporting both paths from
// live state prevents a selected coupling from being labelled "off".
const char* EffectiveName() { return activeEntry ? activeEntry->name : enabled ? "interior-matched" : "off"; }
bool IsEnabled() { return enabled; }
bool IsInteriorMatched() {
  return guardCells!=0 || (activeEntry && activeEntry->assembly==Library::Assembly::OrderedAdjoint);
}

void BeforeDeposit() {
  if (!haveMesh) InitMesh();
  CheckMesh();
  if (!historiesReady) RefreshHistories();
  // This is F E^n. The GC affine response and its push must see the
  // snapshot of the same field generation, including polarization ON.
  depositElectric=currentElectric;
}

void CaptureMagnetization(int offset,int components) {
  // The deposit has already reduced its moment density to real centre
  // owners. Sum the two D34 channels if present: both use the same curl
  // and same magnetic filter. Do not alter either stored channel.
  std::fill(workIn.begin(),workIn.end(),0.0);
  for (const auto& point:ownedPoints) {
    const auto* m=reinterpret_cast<const double*>(point.magnetic+offset);
    for (int d=0;d<3;++d) workIn[3*point.index+d]=m[d]+(components==6 ? m[d+3] : 0.0);
  }
  Collect(workIn);
  Filter(workIn,workInner,true);
  rawMagnetization.assign(3*points,0.0);
  magnetizationDelta.assign(3*points,0.0);
  double cOverFourH[3];
  for (int d=0;d<3;++d) cOverFourH[d]=LightSpeed/(4*width[d]*length_conv);
  // Use the production transpose of the staggered curl. Native ECSIM
  // already deposits c C^T M. This scratch correction is c C^T(F_B-I)M,
  // so the native surface terms stay intact and only volume moments mix.
  for (int k=0;k<shape[2];++k) for (int j=0;j<shape[1];++j) for (int i=0;i<shape[0];++i) {
    const int from=3*Index({i,j,k});
    const double change[3]={workInner[from]-workIn[from],workInner[from+1]-workIn[from+1],
        workInner[from+2]-workIn[from+2]};
    for (int dz=0;dz<2;++dz) for (int dy=0;dy<2;++dy) for (int dx=0;dx<2;++dx) {
      const int to=Index({i+dx,j+dy,k+dz});
      if (to<0) continue; // Outer high-face correction has zero support.
      GYROKINETIC::MagneticStencil::AddCellCurrent(rawMagnetization.data()+3*to,
          workIn.data()+from,cOverFourH,dx,dy,dz);
      GYROKINETIC::MagneticStencil::AddCellCurrent(magnetizationDelta.data()+3*to,
          change,cOverFourH,dx,dy,dz);
    }
  }
}

void PrepareSolve() {
  if (!haveMesh || depositElectric.empty())
    Fail("ECSIM compact filter: requires the filtered GC deposit before assembly");
  CheckMesh();
  SetSolverOrder();
  if (IsInteriorMatched()) {
    // Keep the full native RHS, mass matrix, boundary rows and donors.
    // With G_E=F_E-I, add G_E[Jhat_v+M F_E E^n] + M G_E E^n
    // + c C^T (F_B-I) M_mag to the native particle current. The adjacent
    // Maxwell coefficients and prescribed rows remain native.
    if (rawMagnetization.empty()) Fail("ECSIM interior filter: missing centre magnetization deposit");
    ReadField(workIn,false,CurrentEOffset);
    for (int i=0;i<3*points;++i) {
      workIn[i]*=E_conv;
      workInner[i]=E_conv*depositElectric[i];
    }
    MassAction(workIn,rawMass,true);
    MassAction(workInner,workMass,true);
    for (int i=0;i<3*points;++i) workInner[i]=workMass[i]-rawMagnetization[i];
    Filter(workInner,workOut);
    rhsCurrent.resize(3*points);
    for (int i=0;i<3*points;++i) rhsCurrent[i]=(workOut[i]-workInner[i])+(workMass[i]-rawMass[i])+magnetizationDelta[i];
    return;
  }
  // The mass blocks multiply Gaussian E. Jhat (including the completed
  // magnetization curl) is already in Gaussian current-density units.
  // F^T[Jhat + M F E^n_G] replaces BOTH old particle terms in the RHS.
  for (int i=0;i<3*points;++i) workInner[i]=E_conv*depositElectric[i];
  MassAction(workInner,workMass,true);
  rhsCurrent.resize(3*points);
  Filter(workMass,rhsCurrent);
  if (LinearSolverSettings.Preconditioner!=LinearSolverPreconditioner::None) BuildDiagonal();
  else massDiagonal.clear();
}

double RhsCurrent(Mesh::cDataCornerNode* corner,int component) {
  if (!corner) Fail("ECSIM compact filter: a particle RHS row lacks its owner corner");
  const int index=IndexOf(vertexIndex,corner->GetAssociatedDataBufferPointer());
  if (index<0) return 0.0; // The bounded exterior has no filter correction.
  return rhsCurrent[3*index+component];
}

void AddMassAction(const double* input,double* output,int length) {
  if (length!=3*static_cast<int>(solverOwnedPoint.size()))
    Fail("ECSIM compact filter: matrix vector length disagrees with the physical owners");
  std::fill(workIn.begin(),workIn.end(),0.0);
  for (std::size_t local=0;local<solverOwnedPoint.size();++local) {
    const auto& point=ownedPoints[solverOwnedPoint[local]];
    std::copy_n(input+3*local,3,workIn.data()+3*point.index);
  }
  Collect(workIn);
  Filter(workIn,workInner);
  MassAction(workInner,workMass,false);
  Filter(workMass,workOut);
  // x is E_conv*(E^theta-E^n). Native ECSIM supplied (I+a^2 C^T C)x.
  // Complete A*x with beta F^T M F x, beta=4*pi*theta*dt.
  const double beta=4*Pi*dtTotal*theta;
  if (IsInteriorMatched()) {
    // Native sparse A already contains beta M. Append only the difference
    // beta(F_E^T M F_E-M). Its support is at least one cell inside every
    // constraint row, including rows whose neighbour has prescribed E.
    MassAction(workIn,rawMass,false);
    for (int i=0;i<3*points;++i) workOut[i]-=rawMass[i];
  }
  for (std::size_t local=0;local<solverOwnedPoint.size();++local) {
    const auto& point=ownedPoints[solverOwnedPoint[local]];
    for (int d=0;d<3;++d) output[3*local+d]+=beta*workOut[3*point.index+d];
  }
}

double DiagonalElement(System::cMatrixRow* row,int element) {
  const int index=IndexOf(vertexIndex,row->CornerNode->GetAssociatedDataBufferPointer());
  const int p=row->iVar,q=row->ElementDataTable[element].iVar;
  double value=4*Pi*dtTotal*theta*massDiagonal[9*index+3*p+q];
  if (LinearSolverSettings.Preconditioner==LinearSolverPreconditioner::BlockJacobiFull)
    value+=row->ElementDataTable[element].MatrixElementValue-(p==q ? 1.0 : 0.0);
  // The generic UserBlock path supplies I and calls only on self-columns.
  return value;
}

void AfterSolve() {
  CollectField(thetaElectric,false,OffsetE_HalfTimeStep);
  for (int i=0;i<3*points;++i) workInner[i]=E_conv*thetaElectric[i];
  rawMidpointCurrent.resize(3*points);
  visibleMidpointCurrent.resize(3*points);
  MassAction(workInner,rawMidpointCurrent,true,OffsetE_HalfTimeStep);
  if (IsInteriorMatched()) {
    for (int i=0;i<3*points;++i) workInner[i]=rawMidpointCurrent[i]-rawMagnetization[i];
    Filter(workInner,workOut);
    for (int i=0;i<3*points;++i)
      visibleMidpointCurrent[i]=rawMidpointCurrent[i]+(workOut[i]-workInner[i])+magnetizationDelta[i];
    return;
  }
  // With identical F on the two staggerings, F_E^T C^T = C^T F_B^T.
  // Applying F to the total current also filters the GC moment's
  // transpose deposit, whose source in Jhat was assembled via C^T.
  Filter(rawMidpointCurrent,visibleMidpointCurrent);
}

void AfterFieldUpdate() { RefreshHistories(); }

const double* Electric(const char* address,int offset) {
  if (!enabled) return nullptr;
  const Field* values=nullptr;
  if (offset==CurrentEOffset) values=&currentElectric;
  else if (offset==OffsetE_HalfTimeStep) values=&thetaElectric;
  else if (offset==OffsetE_DepositSnapshot) values=&depositElectric;
  if (!values || values->empty()) Fail("ECSIM compact filter: requested E history has not been produced");
  const int index=IndexOf(vertexIndex,address);
  if (UsesGraph() && (index<0 || electricLinks[index].empty()))
    return reinterpret_cast<const double*>(address+CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+offset);
  return values->data()+3*index;
}

const double* Magnetic(const char* address,int offset) {
  if (!enabled) return nullptr;
  const Field* values=nullptr;
  if (offset==CurrentBOffset) values=&currentMagnetic;
  else if (offset==PrevBOffset) values=&previousMagnetic;
  if (!values || values->empty()) Fail("ECSIM compact filter: requested B history has not been produced");
  const int index=IndexOf(centerIndex,address);
  if (UsesGraph() && (index<0 || magneticLinks[index].empty()))
    return reinterpret_cast<const double*>(address+CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+offset);
  return values->data()+3*index;
}

bool RawMidpointCurrent(Mesh::cDataCornerNode* corner,double current[3]) {
  if (!enabled) return false;
  if (rawMidpointCurrent.empty()) Fail("ECSIM compact filter: midpoint current requested before the solve");
  const int index=IndexOf(vertexIndex,corner->GetAssociatedDataBufferPointer());
  if (index<0) return false;
  std::copy_n(rawMidpointCurrent.data()+3*index,3,current);
  return true;
}

bool FieldVisibleCurrent(Mesh::cDataCornerNode* corner,double current[3]) {
  if (!enabled) return false;
  if (visibleMidpointCurrent.empty()) Fail("ECSIM compact filter: midpoint current requested before the solve");
  const int index=IndexOf(vertexIndex,corner->GetAssociatedDataBufferPointer());
  if (index<0) return false;
  std::copy_n(visibleMidpointCurrent.data()+3*index,3,current);
  return true;
}

bool MassDiagonal(Mesh::cDataCornerNode* corner,double block[9]) {
  if (!enabled || massDiagonal.empty()) return false;
  std::copy_n(massDiagonal.data()+9*IndexOf(vertexIndex,corner->GetAssociatedDataBufferPointer()),9,block);
  return true;
}

#else

static void Install(const Library::Entry& entry,Settings) {
  if (entry.kind!=Kind::Off)
    exit(__LINE__,__FILE__,"ECSIM spatial filter: requires the three-dimensional guiding-centre build");
}
void EnableInteriorMatched(int,const double*,const double*) {
  exit(__LINE__,__FILE__,"ECSIM interior filter: requires the three-dimensional guiding-centre build");
}
// This build has no matched-field operator; its solver receipt must still
// identify the field coupling independently of the Maxwell current mode.
const char* EffectiveName() { return "off"; }
bool IsEnabled() { return false; }
bool IsInteriorMatched() { return false; }
const double* Electric(const char*,int) { return nullptr; }
const double* Magnetic(const char*,int) { return nullptr; }
bool RawMidpointCurrent(Mesh::cDataCornerNode*,double[3]) { return false; }
bool FieldVisibleCurrent(Mesh::cDataCornerNode*,double[3]) { return false; }
bool MassDiagonal(Mesh::cDataCornerNode*,double[9]) { return false; }

#endif

void Configure(Settings selection) {
  // This is a collective startup call (also for an explicit Off). Distinct
  // rank-local choices would mismatch the later mass/curl collectives or
  // apply different RHS and Krylov operators on different owners.
  const int local[2]={static_cast<int>(selection.kind),static_cast<int>(selection.axis)};
  int minimum[2],maximum[2];
  MPI_Allreduce(local,minimum,2,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(local,maximum,2,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (minimum[0]!=maximum[0] || minimum[1]!=maximum[1])
    exit(__LINE__,__FILE__,"ECSIM spatial filter: ranks disagree on filter or seam axis");
  if (const char* reason=Library::Validate(selection)) exit(__LINE__,__FILE__,reason);
  const auto& entry=*Library::Find(selection.kind);
  Install(entry,selection);
  if (ThisThread==0)
    std::printf("ECSIM spatial filter: filter=%s seam_axis=%s\n",entry.name,Library::AxisName(selection.axis));
}

// Original opt-in calls are kept for existing ECSIM applications. They reach
// the same checks and kernel as the typed API and the runtime document.
void EnableCombinedCompact() { Configure({Kind::FullPeriodic}); }
void EnablePlaneSeamMatched(int axis) { Configure({Kind::FlatSeam,static_cast<Axis>(axis)}); }


}
