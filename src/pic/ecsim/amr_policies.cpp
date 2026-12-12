#include "amr_policy_input.h"
#include "particle_weight_transport.h"
#include "gauss_correction.h"
#include "pic.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies {
namespace {
Settings selection;
bool configured=false;

void Require(bool condition,const char* reason) {
  if (!condition) exit(__LINE__,__FILE__,reason);
}

using Wire=std::array<int,5>;
Wire Encode(const Settings& s) {
  return {int(s.weight),int(s.exchange),int(s.population),s.baseParticlesPerCell,s.collarCells};
}

#if _MESH_DIMENSION_ == 3
namespace PB=ParticleBuffer;
using Point=std::array<double,3>;
using Block=ParticleWeightTransport::Block;
constexpr int cells[]{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
struct Cell {
  long* head;
  Point low,high;
};
std::vector<Cell> collar;
const void* builtMesh=nullptr;
unsigned long generation=0;
long splitTotal=0;

// Select physical coarse cells by a cube of neighbouring cell centres on
// the coarse lattice. A two-cell collar therefore includes coarse cells
// approaching a refined edge or corner as well as a refinement face. Octree
// topology is available even where a rank has no allocated particle data.
// Only the owner inserts into its own linked list. A 2:1 interface increases
// the nominal target by 2^3 so each child volume can receive the nominal
// sample count. Presplitting cannot populate a cell with no source plasma.
bool InCollar(Block* block,const Point& centre,const Point& h) {
  const int depth=selection.collarCells;
  const auto* root=Mesh::mesh->rootTree;
  for (int k=-depth;k<=depth;++k) for (int j=-depth;j<=depth;++j) for (int i=-depth;i<=depth;++i) {
    double x[]{centre[0]+i*h[0],centre[1]+j*h[1],centre[2]+k*h[2]};
    bool outside=false;
    for (int d=0;d<3;++d) outside|=x[d]<root->xmin[d] || x[d]>=root->xmax[d];
    if (outside) continue;
    auto* leaf=Mesh::mesh->findTreeNode(x,block);
    if (leaf && leaf->IsUsedInCalculationFlag && leaf->RefinmentLevel>block->RefinmentLevel) return true;
  }
  return false;
}

void BuildCollar() {
  auto* mesh=Mesh::mesh;
  // This implementation uses one level of dyadic refinement and plans from
  // the physical leaf tree. Deeper hierarchies need a target for each level
  // and checked active-cell coverage at compound interfaces.
  int low=std::numeric_limits<int>::max(),high=-1;
  for(auto* b=mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
    if (!b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
    low=std::min(low,int(b->RefinmentLevel));
    high=std::max(high,int(b->RefinmentLevel));
  }
  Require(high>=low && high-low<=1,"ECSIM_AMR_PRESPLIT_REQUIRES_ONE_REFINEMENT_LEVEL");
  for (unsigned ib=0;ib<DomainBlockDecomposition::nLocalBlocks && high>low;++ib) {
    auto* b=DomainBlockDecomposition::BlockTable[ib];
    if (!b->block || b->Thread!=ThisThread || !b->IsUsedInCalculationFlag || b->IsGhostNodeFlag ||
        b->RefinmentLevel!=low) continue;
    Point h;
    for (int d=0;d<3;++d) h[d]=(b->xmax[d]-b->xmin[d])/cells[d];
    for (int k=0;k<cells[2];++k) for(int j=0;j<cells[1];++j) for(int i=0;i<cells[0];++i) {
      const int index[]{i,j,k};
      Cell cell{&b->block->FirstCellParticleTable[i+cells[0]*(j+cells[1]*k)],{}, {}};
      Point centre;
      for(int d=0;d<3;++d) {
        cell.low[d]=b->xmin[d]+index[d]*h[d];
        cell.high[d]=b->xmin[d]+(index[d]+1)*h[d];
        centre[d]=cell.low[d]+h[d]/2;
      }
      if (InCollar(b,centre,h)) collar.push_back(cell);
    }
  }
  builtMesh=mesh;
  generation=mesh->nMeshModificationCounter;
}

struct Candidate {
  long parent;
  double weight;
  Point x,v;
};
struct Split {
  long* head;
  long parent;
  double halfWeight;
  Point minus,plus;
};

bool MakeSplit(const Cell& cell,const Candidate& parent,Split& split) {
  // x_± = x ± δ e_d, v_± = v, and w_± = w/2. Both children remain
  // in the same AMPS block, so their represented numbers W_block*w/2
  // add to W_block*w. Charge, momentum, kinetic energy and the first
  // position moment are identical in exact arithmetic. Displacing along
  // only one coordinate also preserves every shape affine in that
  // coordinate on the containing piece: [S(x_+) + S(x_-)]/2 = S(x).
  // Pick the axis of largest |v| first. Bound δ by half the distance to
  // a cell face or centre knot, with an additional h/16 spatial cap.
  // Staying inside the piece is essential for the identity; clipping two
  // children independently would also lose the first position moment.
  const double half=parent.weight/2;
  if (!(half>0) || half+half!=parent.weight) return false;
  std::array<int,3> axes{0,1,2};
  std::stable_sort(axes.begin(),axes.end(),[&](int a,int b){return std::abs(parent.v[a])>std::abs(parent.v[b]);});
  for(int d:axes) {
    const double width=cell.high[d]-cell.low[d];
    const double centre=cell.low[d]+width/2;
    const double clearance=std::min({parent.x[d]-cell.low[d],cell.high[d]-parent.x[d],std::abs(parent.x[d]-centre)});
    const double distance=std::min(width/16,clearance/2);
    split={cell.head,parent.parent,half,parent.x,parent.x};
    split.minus[d]-=distance;
    split.plus[d]+=distance;
    if (split.minus[d]<parent.x[d] && parent.x[d]<split.plus[d] &&
        cell.low[d]<split.minus[d] && split.plus[d]<cell.high[d] &&
        (split.plus[d]<centre || split.minus[d]>centre)) return true;
  }
  return false;
}

void PlanCell(const Cell& cell,std::vector<Split>& plan,std::vector<Candidate>& candidates) {
  for(int species=0;species<nTotalSpecies;++species) {
    candidates.clear();
    for(long p=*cell.head;p!=-1;p=PB::GetNext(p)) {
      auto* data=PB::GetParticleDataPointer(p);
      if (PB::GetI(data)!=species) continue;
      Candidate c{p,PB::GetIndividualStatWeightCorrection(data),{}, {}};
      PB::GetX(c.x.data(),data);
      PB::GetV(c.v.data(),data);
      Require(std::isfinite(c.weight) && c.weight>0,"ECSIM_AMR_PRESPLIT_INVALID_WEIGHT");
      for(int d=0;d<3;++d) Require(c.x[d]>=cell.low[d] && c.x[d]<=cell.high[d] && std::isfinite(c.v[d]),
                                 "ECSIM_AMR_PRESPLIT_INVALID_CELL_PARTICLE");
      candidates.push_back(c);
    }
    const size_t goal=8*size_t(selection.baseParticlesPerCell);
    if (candidates.size()>=goal) continue;
    size_t remaining=goal-candidates.size();
    // Choose high represented weights first. Their block base and species
    // are identical here, so comparing their corrections gives the same
    // ordering. Use physical state for ties, independent of exchange order.
    std::sort(candidates.begin(),candidates.end(),[](const Candidate& a,const Candidate& b) {
      if (a.weight!=b.weight) return a.weight>b.weight;
      if (a.x!=b.x) return a.x<b.x;
      return a.v<b.v;
    });
    for(const auto& candidate:candidates) {
      Split split;
      if (MakeSplit(cell,candidate,split)) {
        plan.push_back(split);
        if (--remaining==0) break;
      }
    }
  }
}
#endif
}

void BroadcastSettings(Settings& settings) {
  auto values=Encode(settings);
  MPI_Bcast(values.data(),values.size(),MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  settings={Weight(values[0]),Exchange(values[1]),Population(values[2]),values[3],values[4]};
}

void Configure(const Settings& settings) {
  Require(!configured,"ECSIM_AMR_POLICY_ALREADY_CONFIGURED");
  const auto local=Encode(settings);
  auto root=local;
  MPI_Bcast(root.data(),root.size(),MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  int different=root!=local;
  MPI_Allreduce(MPI_IN_PLACE,&different,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Require(!different,"ECSIM_AMR_INCONSISTENT_SETTINGS");
  Require(settings.weight>=Weight::BuildDefault && settings.weight<=Weight::Conservative &&
          settings.exchange>=Exchange::Collective && settings.exchange<=Exchange::Neighbors &&
          settings.population>=Population::None && settings.population<=Population::InterfacePresplit &&
          settings.collarCells>=1 && settings.collarCells<=2 &&
          (settings.population==Population::None ? settings.baseParticlesPerCell==0 :
           settings.baseParticlesPerCell>0 && settings.baseParticlesPerCell<=std::numeric_limits<int>::max()/8),
          "ECSIM_AMR_INVALID_SETTINGS");
  const bool conservative=settings.weight==Weight::Conservative ||
      (settings.weight==Weight::BuildDefault && ParticleWeightTransport::Enabled());
  if (settings.weight!=Weight::BuildDefault || settings.exchange==Exchange::Neighbors)
    ParticleWeightTransport::Select(conservative,settings.exchange==Exchange::Neighbors);
  Require(settings.population==Population::None || conservative,"ECSIM_AMR_PRESPLIT_REQUIRES_CONSERVATIVE_TRANSPORT");
  selection=settings;
  configured=true;
  if (!ThisThread) std::printf("ECSIM_AMR_POLICY_V1 weight_transport=%s weight_exchange=%s particle_population=%s base_particles_per_cell=%d collar_cells=%d\n",
      conservative ? "conservative" : "legacy",settings.exchange==Exchange::Neighbors ? "neighbors" : "collective",
      PresplitEnabled() ? "interface-presplit" : "none",settings.baseParticlesPerCell,settings.collarCells);
}

void ConfigureFromFile(const std::string& path) {
  namespace In=AMPS::Input;
  Settings value;
  int valid=1;
  if (!ThisThread) {
    In::Document doc;
    auto status=In::ParseFile(path,&doc);
    if (status.ok() && (doc.root.blocks.size()!=1 || !doc.root.assignments.empty()))
      status=In::Status::Error(path+": expected exactly one amr: ecsim block");
    if (status.ok()) status=ParseBlock(doc.root.blocks.front(),value);
    if (!status.ok()) {
      std::fprintf(stderr,"%s\n",status.message.c_str());
      valid=0;
    }
  }
  MPI_Bcast(&valid,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  Require(valid,"ECSIM_AMR_INVALID_INPUT");
  BroadcastSettings(value);
  Configure(value);
}

bool Configured() {return configured;}
bool PresplitEnabled() {return selection.population==Population::InterfacePresplit;}

void CheckBeforeStep() {
  if (!PresplitEnabled()) return;
#if _MESH_DIMENSION_ == 3
  ParticleWeightTransport::ValidateSelection();
  // Refinement, periodic image copies, and contact bookkeeping must all
  // use the same physical owner. This first policy only inspects bounded
  // fixed topology. Cloning tracker tags or application-owned state would
  // duplicate identity or extensive per-particle data. Likewise, a body or
  // charge relocation can change the shape-piece argument at a seam, so
  // admit those only in separate linked controls with the correct masks.
  Require(_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_OFF_ &&
          _PIC_PARTICLE_TRACKER_MODE_==_PIC_MODE_OFF_,
          "ECSIM_AMR_PRESPLIT_REQUIRES_BOUNDED_UNTRACKED_MESH");
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  Require(Mesh::mesh->InternalBoundaryList.empty(),"ECSIM_AMR_PRESPLIT_BODY_UNSUPPORTED");
#endif
#if _AMR__CUT_CELL__MODE_ == _AMR__CUT_CELL__MODE__ON_
  Require(CutCell::nBoundaryTriangleFaces==0,"ECSIM_AMR_PRESPLIT_CUT_CELLS_UNSUPPORTED");
#endif
  Require(!DoDivECorrection && !GaussCorrection::Enabled(),"ECSIM_AMR_PRESPLIT_CHARGE_RELOCATION_UNSUPPORTED");
  Require(ParticleSplitting::Mode==ParticleSplitting::_disactivated,"ECSIM_AMR_PRESPLIT_DUPLICATE_SPLITTING");
  long standardLength=_PIC_PARTICLE_DATA__FULL_DATA_LENGTH_;
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  // Mixed-capability builds always allocate a drift-velocity cache. The
  // full-orbit configuration validated above never uses that cache. Allow
  // exactly this extension at its normal aligned offset. Extra history,
  // markers tagged by an application, and other records still need an
  // explicit cloning contract. Avoid trusting an aligned record with
  // enough tail padding to hide an unrecognized extension.
  constexpr long alignment=alignof(double);
  const long driftStart=(standardLength+alignment-1)/alignment*alignment;
  Require(GYROKINETIC::DriftVelocityOffset==driftStart && _ALIGN_STATE_VECTORS_BASE_<=alignment,
          "ECSIM_AMR_PRESPLIT_CUSTOM_PARTICLE_DATA_UNSUPPORTED");
  standardLength=driftStart+3*sizeof(double);
#endif
  Require(PB::ParticleDataLength==standardLength,"ECSIM_AMR_PRESPLIT_CUSTOM_PARTICLE_DATA_UNSUPPORTED");
  Require(!builtMesh || (Mesh::mesh==builtMesh && Mesh::mesh->nMeshModificationCounter==generation),
          "ECSIM_AMR_PRESPLIT_MESH_CHANGED");
#else
  Require(false,"ECSIM_AMR_PRESPLIT_REQUIRES_3D");
#endif
}

long AfterExchange() {
  if (!PresplitEnabled()) return 0;
  CheckBeforeStep();
#if _MESH_DIMENSION_ == 3
  if (!builtMesh) BuildCollar();
  std::vector<Split> plan;
  std::vector<Candidate> candidates;
  for(const auto& cell:collar) if (*cell.head!=-1) PlanCell(cell,plan,candidates);
  int overflow=plan.size()>size_t(PB::GetMaxNPart()-PB::GetTotalParticleNumber());
  MPI_Allreduce(MPI_IN_PLACE,&overflow,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Require(!overflow,"ECSIM_AMR_PRESPLIT_PARTICLE_CAPACITY");
  for(auto& split:plan) {
    const long child=PB::GetNewParticle(*split.head);
    PB::CloneParticle(child,split.parent);
    auto* parent=PB::GetParticleDataPointer(split.parent);
    auto* daughter=PB::GetParticleDataPointer(child);
    PB::SetX(split.minus.data(),parent);
    PB::SetX(split.plus.data(),daughter);
    PB::SetIndividualStatWeightCorrection(split.halfWeight,parent);
    PB::SetIndividualStatWeightCorrection(split.halfWeight,daughter);
  }
  // Even when S is unchanged in the weighted sum, the consistent response
  // contains products of shapes S_i S_j and the old-B rotation sampled at
  // each position. Assemble both current and mass from the new positions.
  // This population policy conserves moments at its zero-time operation; it
  // is not a discrete trajectory-current correction or a noise guarantee.
  long added=plan.size();
  long globalAdded=added;
  MPI_Allreduce(MPI_IN_PLACE,&globalAdded,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  splitTotal+=globalAdded;
  if (!ThisThread) std::printf("ECSIM_AMR_PRESPLIT_V1 added=%ld cumulative=%ld\n",globalAdded,splitTotal);
  return added;
#else
  return 0;
#endif
}
}
