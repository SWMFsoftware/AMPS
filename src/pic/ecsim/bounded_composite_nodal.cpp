#include "bounded_composite_nodal.h"

// Include Eigen after the AMPS configuration but before its C-library
// wrappers. It is a header-only dependency of the opt-in B1 fixture.
#include "picGlobal.dfn"
#ifdef AMPS_B1_PRESCRIBED_PULSE
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/SparseCholesky>
#include <eigen3/Eigen/SparseLU>
#include <eigen3/Eigen/SparseQR>
#endif
#include "pic.h"
#include "pic_openmp_partition.h"
#include "pic_sphere_contact.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal {

namespace {
StepReport report;
}

const StepReport& LastStep() {return report;}
}

#if defined(AMPS_LINKED_COCHAIN_PUSH) && _MESH_DIMENSION_ == 3
#include "composite_nodal.h"
#include "amr_policies.h"
#include "bounded_magnetic.h"
#include "bounded_radiation.h"
#include "bounded_openmp.h"
#include "bounded_field_storage.h"
#include "bounded_full_orbit_fields.h"
#include "compatible_field_gather.h"
#include "compatible_field_krylov.h"
#include "linear_solver_input.h"
#include "gmres/share_cycle.h"
#include "comoving_current.h"
#include "gauss_correction.h"
#include "insulating_body_charge.h"
#include "linked_particle_fields.h"
#include "magnetic_diffusion.h"
#include "native_amr_operator.h"
#include "particle_units.h"
#include "particle_population/population_response.h"
#include "particle_weight_transport.h"
#include "spatial_filter.h"
#include "sphere_material.h"
#include "standalone_restart.h"

#include <atomic>
#include <chrono>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>
#include <sstream>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal {
namespace {
namespace N=CompositeNodal;
namespace K=LinkedCochainCrossing;
namespace C=LinkedCochainAMR;
namespace V=C::LinkedVacuum;
namespace P=LinkedCochainParticleWork;
namespace PB=PIC::ParticleBuffer;
namespace Audit=PIC::ParticlePopulation::Response;
using Vec=N::Vector;
using Index=N::Point;
using Block=ParticleWeightTransport::Block;
using N::Values;
using Tensor=std::array<Vec,3>;
constexpr double fourPi=4.*3.141592653589793238462643383279502884;
constexpr double certificate=1.e-10;
constexpr Index cells{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};

void Check(bool ok,const char* message) {
  if(!ok) exit(__LINE__,__FILE__,message);
}

template<class Fn>
void EachCell(Fn callback) {
  for(unsigned b=0;b<DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* leaf=DomainBlockDecomposition::BlockTable[b];
    if(!leaf->block || leaf->Thread!=ThisThread || leaf->IsGhostNodeFlag ||
       !leaf->IsUsedInCalculationFlag) continue;
    for(int k=0;k<cells[2];++k) for(int j=0;j<cells[1];++j) for(int i=0;i<cells[0];++i)
      callback(leaf,i,j,k,Index{i,j,k});
  }
}

double* Corner(Block* b,int i,int j,int k) {
  return reinterpret_cast<double*>(b->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))
      ->GetAssociatedDataBufferPointer()+CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
}

double* Centre(Block* b,int i,int j,int k) {
  return reinterpret_cast<double*>(b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))
      ->GetAssociatedDataBufferPointer()+CPLR::DATAFILE::Offset::MagneticField.RelativeOffset);
}

void CheckInitialField(const double* values,const Vec& expected) {
  for(int d=0;d<3;++d)
    Check(std::isfinite(values[d]) && std::abs(values[d]-expected[d])<=
          8.*std::numeric_limits<double>::epsilon()*std::max(std::abs(expected[d]),1.),
          "ECSIM_COMPOSITE_NODAL_REQUIRES_UNIFORM_INITIAL_FIELDS");
}

struct Cell {
  Block* block;
  Index index;
  int bin;
  std::size_t leaf;
  std::array<Tensor,36> response;
};

struct Particle {
  Vec position, b, midpointE, drift, motional;
  bool sampled=false;
};

using Catalogue=std::vector<N::Leaf>;


// AMPS replicates the physical octree topology. Enumerate geometry on every
// rank and use the owner lists separately for particle work. Integer keys
// translate the physical origin away before mapping to the finest spacing.
struct Geometry {
  Vec origin{};
  Catalogue leaves;
  double tick=std::numeric_limits<double>::infinity();
  int wallTick=0,coarseWidth=0;
  const bool periodic;
  // Wall-treatment library: axes made periodic on an otherwise bounded box
  // (bit d = axis d). Zero keeps the bounded geometry unchanged.
  unsigned periodicAxes=0u;

  bool Physical(const Block* b) const {
    if(!b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) return false;
    if(periodic) {
      namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
      for(int d=0;d<3;++d)
        if(b->xmin[d]<Periodic::xminOriginal[d] || b->xmax[d]>Periodic::xmaxOriginal[d])
          return false;
    }
    return true;
  }

  PeriodicFieldKeys FieldKeys() const {
    // All cell keys have already been translated to the physical
    // origin. The operator identifies only the trace masters across
    // each seam. Image blocks never acquire field rows or volume.
    PeriodicFieldKeys keys;
    if(periodic) keys.period.fill(wallTick);
    else for(int d=0;d<3;++d) if(periodicAxes&(1u<<d)) keys.period[d]=wallTick;
    return keys;
  }

  int Tick(double x) const {
    const double q=x/tick;
    Check(std::isfinite(q) && std::abs(q)<std::numeric_limits<int>::max(),
          "ECSIM_COMPOSITE_NODAL_TICK_OVERFLOW");
    const int key=std::lround(q);
    Check(std::abs(q-key)<=8.*std::numeric_limits<double>::epsilon()*std::max(std::abs(q),1.),
          "ECSIM_COMPOSITE_NODAL_OFF_LATTICE");
    return key;
  }

  Index Key(const Block* b,const Index& idx,double width) const {
    Index key{};
    for(int d=0;d<3;++d) key[d]=Tick(b->xmin[d]-origin[d])+idx[d]*Tick(width);
    return key;
  }

  explicit Geometry(bool periodicFixture=false):periodic(periodicFixture) {
    namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
    const auto* root=Mesh::mesh->rootTree;
    const double* lower=periodic ? Periodic::xminOriginal : root->xmin;
    const double* upper=periodic ? Periodic::xmaxOriginal : root->xmax;
    std::copy_n(lower,3,origin.begin());
    for(auto* b=Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
      if(!Physical(b)) continue;
      const double width=(b->xmax[0]-b->xmin[0])/cells[0];
      Check(std::isfinite(width) && width>0.,"ECSIM_COMPOSITE_NODAL_INVALID_LEAF");
      tick=std::min(tick,width);
    }
    Check(std::isfinite(tick),"ECSIM_COMPOSITE_NODAL_EMPTY_MESH");
    wallTick=Tick(upper[0]-origin[0]);
    for(int d=1;d<3;++d)
      Check(Tick(upper[d]-origin[d])==wallTick,"ECSIM_COMPOSITE_NODAL_REQUIRES_CUBE");
    long double volume=0.;
    for(auto* b=Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
      if(!Physical(b)) continue;
      const double width=(b->xmax[0]-b->xmin[0])/cells[0];
      const int size=Tick(width);
      coarseWidth=std::max(coarseWidth,size);
      Check(size==1 || size==2,"ECSIM_COMPOSITE_NODAL_REQUIRES_TWO_LEVELS");
      for(int d=1;d<3;++d)
        Check(Tick((b->xmax[d]-b->xmin[d])/cells[d])==size,
              "ECSIM_COMPOSITE_NODAL_REQUIRES_CUBIC_CELLS");
      for(int k=0;k<cells[2];++k) for(int j=0;j<cells[1];++j) for(int i=0;i<cells[0];++i) {
        const auto key=Key(b,{i,j,k},width);
        for(int d=0;d<3;++d)
          Check(key[d]>=0 && key[d]<=wallTick-size,"ECSIM_COMPOSITE_NODAL_LEAF_OUTSIDE_DOMAIN");
        leaves.push_back({key,size});
        volume+=size*size*size;
      }
    }
    Check(volume==static_cast<long double>(wallTick)*wallTick*wallTick,
          "ECSIM_COMPOSITE_NODAL_DOMAIN_COVERAGE");
    std::sort(leaves.begin(),leaves.end(),[](const auto& a,const auto& b) {
      return std::tie(a.lower[2],a.lower[1],a.lower[0])<
             std::tie(b.lower[2],b.lower[1],b.lower[0]);
    });
  }
};

#include "composite_nodal_drift.h"
#include "bounded_owned_layout.h"
#ifdef AMPS_B1_PRESCRIBED_PULSE
#include "bounded_b1_pulse.h"
#endif

class Advance {
  const Settings settings;
  const Vec origin;
  Catalogue leaves;
  N::Operator mesh;
  BoundedMagnetic::Plan magneticGather;
  std::unique_ptr<BoundedRadiation::Plan> radiation;
  std::array<long double,6> outgoingFieldWork{};
  std::unique_ptr<BoundedFieldStorage::ParticleShapes> particleShapes;
  std::unique_ptr<BoundedFieldStorage::CurlRows> packedCurl;
  // field_partition = distributed: rank shares of the curl, its transpose
  // and the nodal magnetic projection, gathered back to replicated vectors.
  std::unique_ptr<BoundedFieldStorage::FieldPartition> fieldPartition;
  // field_sums = ordered: fixed-order source, response and moment sums.
  std::unique_ptr<BoundedFieldStorage::OrderedSum> orderedSum;
  // field_sums = owner (stage 3, step 3.1): the owned field layout, its
  // routes and the owner-blocked scalar sums (bounded_owned_layout.h).
  std::unique_ptr<OwnedField::Layout> ownedLayout;
  // field_partition = owned (stage 3): the whole step takes the owned path
  // (StepOwned; the drift in OwnedField::Layout::DeriveDrift since step
  // 3.2, the field kernels since step 3.4).
  bool ownedDrift=false;
  unsigned long long momentShapes=0, gatherShapes=0;
  unsigned long long curlCalls=0, transposeCalls=0;
  std::vector<Cell> owned;
#ifdef AMPS_B1_PRESCRIBED_PULSE
  std::unique_ptr<B1Pulse::Advance> pulse;
  std::unique_ptr<B1Pulse::Advance> loaded;
  bool splitSource=false;
  long loadedIdOffset=-1;
#endif
  std::vector<std::size_t> free;
  std::vector<Particle> samples;
  std::unordered_map<long,std::size_t> sampleById;
  using CornerVectors=std::array<Vec,8>;
  struct CornerTerm {std::size_t cell; unsigned corner; double weight;};
  BoundedOpenMP::OrderedIncidence<CornerTerm> cornerScatter;
  // The deposit and operator execute in sequence, so one staging buffer
  // suffices for their per-cell vectors. No worker copies the full field.
  mutable std::vector<CornerVectors> stagedCorners;
  std::vector<std::size_t> sampleOffset;
  std::vector<std::vector<double>> gatherScratch;
  const int fieldThreads=BoundedOpenMP::settings.fieldThreads;
  const bool threadDeposit=BoundedOpenMP::settings.cellDeposit && fieldThreads>1;
  const bool threadGather=BoundedOpenMP::settings.gatherSamples && fieldThreads>1;
  const bool threadOperator=BoundedOpenMP::settings.threadedOperator && fieldThreads>1;
  const bool threadAssembly=BoundedOpenMP::settings.threadedAssembly && fieldThreads>1;
  Values e,b,mid,rootVolume;
  // Only the diagnostic arm saves an explicit endpoint. The I1 runtime
  // needs neither that history nor an additional full-size field vector.
  Values diagnosticPreviousE;
  AMPS::GMRES::Workspace gmresWorkspace;
  const SolverConfig::LinearSolverInput gmres=SolverConfig::LinearSolverSelection();
  // Share the leaf response and boundary rules with the reference.
  // The native policy assembles that response once per electric solve.
  std::unique_ptr<NativeAMR::ElectricRows> rows;
  Values preparedSource;
  bool prepared=false;
  const bool compareReference;
  const int nativeKrylovLength=LinearSolverSettings.MaxIterPerCall;
  const int nativeKrylovRestarts=LinearSolverSettings.MaxRestarts;
  const decltype(Mesh::mesh) tree=Mesh::mesh;
  const unsigned long generation=tree->nMeshModificationCounter;
  const double dt=dtTotal;
  const double half=.5*dt;
  const int wallTick;
  const double tick;
  const bool periodic;
  std::unique_ptr<BoundedComoving> comoving;
  // Step-integrated works and signed charge witness. WorkScalar uses
  // laboratory velocities and the total electric field supplied to the mover.
  enum WorkTerm { PerturbationRelative, LaboratoryWork, ShiftWork, ShiftX, ShiftY, ShiftZ, Charge, Count };
  std::array<long double,Count> currentAudit{};
  double sourceError=0.;
  long long dispatched=0;
  std::unique_ptr<std::atomic<unsigned char>[]> claims;
  std::size_t claimCapacity=0;
  std::atomic<bool> invalidClaim{false};
  double fieldDefect=0.,maxE=0.,maxB=0.;
  int solveColumns=0,solveRestarts=0,solveActions=0;
  double shadowFieldNorm=0.,shadowResidual=0.,shadowMatrixError=0.;
  double relative=0.;
  // Block-Jacobi factorization of the current native solve: rank-0 wall
  // time in seconds and the global inverse check (FactorBlockJacobi).
  double pcSetupSeconds=0.,pcInverseDefect=0.;

  Vec LocalPosition(const Vec& world) const {
    return {world[0]-origin[0],world[1]-origin[1],world[2]-origin[2]};
  }

  // All ranks hold the same geometry and field vectors. K and j0, in
  // contrast, use only locally owned markers before the dual sums. There
  // is one global electric system. Each leaf gets a single old B value.
  void Sum(Values& v) const {
    Check(v.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max()),
          "ECSIM_COMPOSITE_NODAL_MPI_COUNT_OVERFLOW");
    MPI_Allreduce(MPI_IN_PLACE,v.data(),int(v.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  }

  Values Restrict(const Values& full,bool scaled=false) const {
    Values result(free.size());
    for(std::size_t i=0;i<free.size();++i)
      result[i]=scaled ? full[free[i]]/rootVolume[i] : full[free[i]];
    return result;
  }

  Values Expand(const Values& value) const {
    Values full(e.size());
    for(std::size_t i=0;i<free.size();++i) full[free[i]]=value[i]/rootVolume[i];
    return full;
  }

  Values Mass(Values value) const {
    for(std::size_t i=0;i<value.size();++i) value[i]*=mesh.volume[i];
    return value;
  }

  template<class Compute>
  static auto Measure(BoundedOpenMP::Phase phase,const Compute& compute) {
    BoundedOpenMP::Timer timing(phase);
    return compute();
  }

  bool StorageWitness() const {
    return BoundedOpenMP::settings.diagnostics==BoundedOpenMP::Diagnostics::Witness;
  }

  // Evaluate the original shape on the identical particle and field state
  // in witness runs. Timing runs use only the selected storage.
  template<class Visit>
  void VisitShape(std::size_t leaf,const Vec& position,const Visit& visit,
                  std::vector<double>* scratch=nullptr) {
    if(!particleShapes) {
      for(const auto& [node,weight]:mesh.Shape(leaf,leaves[leaf],position))
        visit(node,weight);
      return;
    }
    if(!StorageWitness()) {
      particleShapes->Visit(leaf,leaves[leaf],tick,position,visit,nullptr,scratch);
      return;
    }
    const auto reference=mesh.Shape(leaf,leaves[leaf],position);
    try {
      particleShapes->Visit(leaf,leaves[leaf],tick,position,visit,&reference,scratch);
    } catch(const std::runtime_error& error) {
      std::fprintf(stderr,"ECSIM_BOUNDED_SHAPE_MISMATCH rank=%d step=%llu leaf=%zu position=%.17g,%.17g,%.17g %s\n",
                   ThisThread,report.step+1,leaf,position[0],position[1],position[2],error.what());
      if(scratch) throw; // The initiating thread handles a worker failure.
      Check(false,"ECSIM_BOUNDED_SHAPE_MISMATCH");
    }
  }

  void CheckStorageBits(const Values& result,const Values& reference,const char* operation) const {
    Check(result.size()==reference.size(),"ECSIM_BOUNDED_CURL_SIZE");
    if(std::memcmp(result.data(),reference.data(),result.size()*sizeof(double))==0) return;
    for(std::size_t i=0;i<result.size();++i)
      if(std::memcmp(&result[i],&reference[i],sizeof(double))!=0) {
        std::fprintf(stderr,"ECSIM_BOUNDED_STORAGE_MISMATCH rank=%d step=%llu operation=%s index=%zu packed=%a map=%a\n",
                     ThisThread,report.step+1,operation,i,result[i],reference[i]);
        Check(false,"ECSIM_BOUNDED_STORAGE_MISMATCH");
      }
  }

  Values Curl(const Values& electric,bool original=false,bool allowThreads=true) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Curl);
    if(!packedCurl || original) return mesh.Curl(electric);
    ++curlCalls;
    // A partitioned evaluation is collective; every caller below runs on all ranks.
    auto result=fieldPartition ? fieldPartition->Curl(*packedCurl,electric)
        : packedCurl->Apply(electric,allowThreads && !rows && threadOperator ? fieldThreads : 1);
    if(StorageWitness()) CheckStorageBits(result,mesh.Curl(electric),"curl");
    return result;
  }

  Values CurlTranspose(const Values& magnetic,bool original=false,bool allowThreads=true) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::CurlTranspose);
    if(!packedCurl || original) return mesh.CurlTranspose(magnetic);
    ++transposeCalls;
    auto result=fieldPartition ? fieldPartition->Transpose(magnetic)
        : packedCurl->Transpose(mesh,magnetic,allowThreads && !rows && threadOperator ? fieldThreads : 1);
    if(StorageWitness()) CheckStorageBits(result,mesh.CurlTranspose(magnetic),"transpose");
    return result;
  }

  void PrepareDrift(const Values& nodalB) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Drift);
    Measure(BoundedOpenMP::Phase::DriftBegin,[&]{
      // field_partition = owned re-zeroes the accumulators on T only. The
      // shape kernel writes T only (CoversSupport), so every other entry
      // stays +0, as Begin leaves it.
      if(ownedDrift) for(auto i:ownedLayout->touched) comoving->moment[i]={};
      else comoving->Begin();
    });
    {
      BoundedOpenMP::Timer moments(BoundedOpenMP::Phase::Moment);
      for(const auto& cell:owned) {
        for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p)) {
          Vec x{},v{};
          PB::GetX(x.data(),p);
          PB::GetV(v.data(),p);
          const int spec=PB::GetI(p);
          const double mass=Units::ParticleChargeMass(spec).mGaussian*
              cell.block->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(p);
          VisitShape(cell.leaf,LocalPosition(x),[&](std::size_t node,double shape) {
            comoving->Add(node,mass*shape,v);
          });
          ++momentShapes;
        }
      }
    }
    BoundedOpenMP::Timer finish(BoundedOpenMP::Phase::DriftFinish);
    if(StorageWitness() && orderedSum)
      Check(orderedSum->CoversSupport(comoving->moment.data()->data(),4),"ECSIM_BOUNDED_ORDERED_SUM_SUPPORT");
    // field_sums = owner, witness: keep the local moments for the P2 shadow.
    Values localMoments;
    if(StorageWitness() && ownedLayout)
      localMoments.assign(comoving->moment.data()->data(),comoving->moment.data()->data()+4*comoving->moment.size());
    if(ownedDrift) {
      // field_partition = owned: P2 of the moments, then the owned drift on T.
      Measure(BoundedOpenMP::Phase::DriftSum,[&]{ownedLayout->FoldMoments(*comoving);});
      // DeriveDrift times its compute (drift_smooth) and exchange
      // (owned_exchange) parts itself, so no timer encloses it here.
      ownedLayout->DeriveDrift(*comoving,nodalB,StorageWitness());
      // The witness re-derives with the stage-2 nodal B (WitnessState).
      if(StorageWitness()) WitnessOwnedDrift(localMoments,reference.nodal);
      return;
    }
    comoving->Finish(nodalB);
    if(StorageWitness() && ownedLayout) {
      ownedLayout->ShadowFold(std::move(localMoments),comoving->moment.data()->data(),4);
      if(comoving->Partitioned()) {
        ownedLayout->ShadowRatio(comoving->moment);
        ownedLayout->ShadowCharts();
      }
    }
    if(StorageWitness() && comoving->Partitioned()) {
      // Re-derive from the same summed moments with the replicated filter.
      const auto velocity=comoving->velocity,motional=comoving->motional;
      const auto empty=comoving->empty;
      const double deviation=comoving->maxBulkDeviation;
      comoving->Derive(nodalB,false);
      CheckStorageBits(velocity,comoving->velocity,"drift_velocity");
      CheckStorageBits(motional,comoving->motional,"drift_motional");
      CheckStorageBits(Values{deviation,double(empty)},
                       Values{comoving->maxBulkDeviation,double(comoving->empty)},"drift_summary");
    }
  }

  // field_partition = owned, witness runs (test W1 for the drift): the owned
  // drift against the stage-2 distributed drift (the ordered moment sum,
  // then DerivePartitioned with its chart gathers) formed from the same
  // local moments. The folded moments on M and velocity and motional on T
  // must agree bit for bit. Afterwards the owned path's invariants are
  // restored: moment +0 outside T, and velocity and motional NaN outside T,
  // so a later read outside T would surface as NaN. Collective.
  void WitnessOwnedDrift(const Values& localMoments,const Values& nodalB) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    std::vector<std::array<double,4>> folded;
    folded.reserve(layout.masters.size());
    for(auto i:layout.masters) folded.push_back(comoving->moment[i]);
    Values velocity,motional;
    velocity.reserve(3*layout.touched.size());
    motional.reserve(3*layout.touched.size());
    for(auto i:layout.touched) for(int d=0;d<3;++d) {
      velocity.push_back(comoving->velocity[3*i+d]);
      motional.push_back(comoving->motional[3*i+d]);
    }
    std::copy(localMoments.begin(),localMoments.end(),comoving->moment.data()->data());
    comoving->SumMoments();
    comoving->Derive(nodalB,true);
    const char* what=nullptr;
    std::size_t where=0;
    for(std::size_t k=0;k<layout.masters.size() && !what;++k)
      if(std::memcmp(folded[k].data(),comoving->moment[layout.masters[k]].data(),4*sizeof(double))!=0) {
        what="moment";
        where=layout.masters[k];
      }
    for(std::size_t k=0;k<layout.touched.size() && !what;++k) {
      const auto i=layout.touched[k];
      if(std::memcmp(&velocity[3*k],&comoving->velocity[3*i],3*sizeof(double))!=0) what="velocity";
      else if(std::memcmp(&motional[3*k],&comoving->motional[3*i],3*sizeof(double))!=0) what="motional";
      where=i;
    }
    if(what) std::fprintf(stderr,"ECSIM_OWNED_DRIFT_MISMATCH rank=%d step=%llu value=%s master=%zu\n",
                          ThisThread,report.step+1,what,where);
    layout.shadowChecks+=3;
    OwnedField::CheckAll(!what,"ECSIM_OWNED_DRIFT_MISMATCH",MPI_GLOBAL_COMMUNICATOR);
    const double nan=std::numeric_limits<double>::quiet_NaN();
    std::vector<char> inT(comoving->moment.size());
    for(auto i:layout.touched) inT[i]=1;
    for(std::size_t i=0;i<inT.size();++i) if(!inT[i]) {
      comoving->moment[i]={};
      for(int d=0;d<3;++d) comoving->velocity[3*i+d]=comoving->motional[3*i+d]=nan;
    }
  }

  // ---- stage 3, step 3.3: owned field kernels (design section 7) ----------
  // field_partition = owned. Each kernel writes only its output set (named
  // below; global indexing, as everywhere in the advance), with the
  // per-entry expression of the stage-2 full-vector code it replaces, so
  // every owned output is bitwise the stage-2 value:
  //   f         Axpy(Axpy(Mass(e),half,L^T V_B b),-4 pi half,j0)      on M
  //   f/sqrt(V) Restrict(f,true)                                      on F
  //   mid       ExpandOwned(previous+1*midpoint), plus +0 as the
  //             MPI_SUM Allreduce of disjoint parts adds, on M; the
  //             caller's P1 (MidHalo) completes T
  //   K mid     Response: the owned cells scattered into T from +0;
  //             the caller's P2 (fold) gives                          M
  //   applied   Axpy(Axpy(Mass(mid),half^2,L^T V_B curl),4 pi half,K mid)
  //             + (half*diagonal)*mid with the radiation closure      on M
  //   residual  applied-f on M; its Restrict(.,true) on F
  //   en        Axpy(Diff(mid,e),1,mid)                               on T
  //   bn        Axpy(b,-dt,curl)                                      on L and H
  //   jmid      Axpy(j0,1,K mid)                                      on M
  // Inputs are read on the held sets only: e on T, b and curl on L and H,
  // j0 and K mid on M, mid on T. Machine arithmetic: double, -O3 without
  // -march or -ffast-math (no contraction), so the same operation sequence
  // gives the same bits. Step 3.3 checked them on NaN-poisoned shadow
  // vectors next to the stage-2 step; from step 3.4 they are the step
  // (StepOwned below), checked by the witness (Witness* below).
  void OwnedRhs(const Values& eIn,const Values& bIn,const Values& j0In,Values& fOut) const {
    const auto& layout=*ownedLayout;
    const double source=-fourPi*half;
    layout.Transpose(bIn,[&](std::size_t k,double transposed) {
      const auto i=layout.masterDofs[k];
      double value=eIn[i]*mesh.volume[i];
      value+=half*transposed;
      value+=source*j0In[i];
      fOut[i]=value;
    });
  }
  void OwnedScaled(const Values& masterVector,Values& freeOut) const {
    for(auto k:ownedLayout->freeOwned) freeOut[k]=masterVector[free[k]]/rootVolume[k];
  }
  void OwnedMid(const Values& midpointRows,Values& out) const {
    const auto& layout=*ownedLayout;
    for(auto i:layout.masterDofs) out[i]=0.;
    const auto& own=rows->OwnedRows();
    const auto& root=rows->SqrtVolume();
    for(std::size_t k=0;k<own.size();++k)
      for(int d=0;d<3;++d) out[3*own[k]+d]=midpointRows[3*k+d]/root[own[k]]+0.;
  }
  void OwnedResponse(const Values& v,Values& out) const {
    const auto& layout=*ownedLayout;
    for(auto i:layout.touched) std::fill_n(out.data()+3*i,3,0.);
    for(const auto& cell:owned) {
      const auto response=CellResponse(cell,v);
      const auto& corners=mesh.CornerTrace(cell.leaf);
      for(unsigned c=0;c<8;++c) N::Operator::Scatter(corners[c],response[c],1.,out);
    }
  }
  void OwnedApplied(const Values& midIn,const Values& curlIn,const Values& kIn,Values& out) const {
    const auto& layout=*ownedLayout;
    const double curlScale=half*half,responseScale=fourPi*half;
    const Values* diagonal=radiation ? &radiation->Diagonal() : nullptr;
    layout.Transpose(curlIn,[&](std::size_t k,double transposed) {
      const auto i=layout.masterDofs[k];
      double value=midIn[i]*mesh.volume[i];
      value+=curlScale*transposed;
      value+=responseScale*kIn[i];
      if(diagonal) value+=(half*(*diagonal)[i])*midIn[i];
      out[i]=value;
    });
  }
  // residualOut may be appliedIn (in place).
  void OwnedResidual(const Values& appliedIn,const Values& fIn,Values& residualOut,Values& freeOut) const {
    for(auto i:ownedLayout->masterDofs) residualOut[i]=appliedIn[i]-fIn[i];
    OwnedScaled(residualOut,freeOut);
  }
  // j0InOut becomes jmid on M.
  void OwnedUpdate(const Values& midIn,const Values& eIn,const Values& bIn,const Values& curlIn,const Values& kIn,
                   Values& enOut,Values& bnOut,Values& j0InOut) const {
    const auto& layout=*ownedLayout;
    const double faraday=-dt;
    for(auto i:layout.touched) for(int d=0;d<3;++d) {
      const auto n=3*i+d;
      double value=midIn[n]-eIn[n];
      value+=1.*midIn[n];
      enOut[n]=value;
    }
    for(auto l:layout.heldLeaves) for(int d=0;d<3;++d) {
      const auto n=3*l+d;
      bnOut[n]=bIn[n]+faraday*curlIn[n];
    }
    for(auto i:layout.masterDofs) j0InOut[i]+=1.*kIn[i];
  }

  // ---- stage 3, step 3.4: storage of the owned step ------------------------
  // Design section 6: persistent global-length vectors, allocated once
  // (AllocateOwned, in the constructor). Each owned kernel writes only its
  // output set, so the step performs no full-length allocation, fill, copy
  // or loop. e and b swap with en and bn; preparedSource holds j0, then
  // jmid (the update adds K mid in place). Valid entries: e, mid, nodal and
  // en on T; b, curl and bn on L and H; j0 and K mid on M after their folds
  // (local partials on G); f, applied (then the residual, in place) and
  // jmid on M; scaled and sr on F. Nothing reads outside these sets: S1
  // checks the term lists, W1 the step by NaN poisoning.
  struct OwnedStore {Values nodal,f,scaled,curl,response,applied,sr,en,bn;};
  OwnedStore store;
  void AllocateOwned() {
    const double fill=StorageWitness() ? std::numeric_limits<double>::quiet_NaN() : 0.;
    for(auto* v:{&store.nodal,&store.f,&store.response,&store.applied,&store.en,&preparedSource})
      v->assign(e.size(),fill);
    for(auto* v:{&store.curl,&store.bn}) v->assign(b.size(),fill);
    for(auto* v:{&store.scaled,&store.sr}) v->assign(free.size(),fill);
    if(!StorageWitness()) return;
    // Witness runs: the entries of e and mid outside T, and of b outside L
    // and H, become NaN as well (e, b and mid are zero here).
    const auto& layout=*ownedLayout;
    Values held;
    HoldMasters(e,layout.touched,held);
    e.swap(held);
    HoldMasters(mid,layout.touched,held);
    mid.swap(held);
    HoldLeaves(b,held);
    b.swap(held);
  }

  // ---- stage 3, step 3.4: witness of the owned step (test W1) --------------
  // In field_partition = owned witness runs, every step. The owners' e and
  // b are gathered bit for bit (OwnedField::Layout::GatherOwned, one
  // MPI_Allgatherv each; no reduction, so -0 stays -0), and every ghost (e
  // on G, b on H) must equal its owner's value. The stage-2 full-vector
  // operators of field_partition = distributed with field_sums = owner
  // (FieldPartition::MagneticNodes, Plan::Prepare, OrderedSum::Sum,
  // FieldPartition::Transpose and Curl, Response, and the Mass, Axpy and
  // Diff expressions) then run on the gathered copies, and each owned
  // output is compared bit for bit (memcmp) with the stage-2 value on its
  // output set, ghosts included: nodal B, velocity and motional on T, the
  // interface totals read by L, j0 on M, f on M, f/sqrt(V) on F, mid on T,
  // curl on L and H, K mid on M, applied and the residual on M, the scaled
  // residual on F, en on T, bn on L and H and jmid on M; the owner-sum
  // partials of both (10 value bytes); the S3 bounds of the owner sums
  // against the sequential sums of the stage-2 vectors; max|E| and max|B|.
  // Poisoning: the real vectors are NaN outside their valid sets
  // (AllocateOwned), the interface centres and totals are NaN outside the
  // evaluated subset, j0 and K mid are NaN on G after their folds, so a
  // read outside the held sets reaches an output as NaN (0*NaN is NaN). A
  // difference prints ECSIM_OWNED_OPERATOR_MISMATCH (rank, step, value,
  // item) and stops the run. The stage-2 copies (about 17 global-length
  // vectors per rank) exist in witness runs only; the witness changes no
  // owned value (test W2).
  struct OwnedReference {
    Values e,b,nodal,j0,f,scaled,mid,curl,response,applied,residual,sr,en,bn,jmid;
    std::vector<Vec> totals;
  };
  OwnedReference reference;
  static void Poison(Values& v,std::size_t n) {v.assign(n,std::numeric_limits<double>::quiet_NaN());}
  bool SameOn(const char* name,const Values& result,const Values& reference,const OwnedField::Items& items,
              int width) const {
    for(auto item:items)
      if(std::memcmp(&result[width*item],&reference[width*item],width*sizeof(double))!=0) {
        std::fprintf(stderr,"ECSIM_OWNED_OPERATOR_MISMATCH rank=%d step=%llu value=%s item=%zu owned=%a stage2=%a\n",
                     ThisThread,report.step+1,name,item,result[width*item],reference[width*item]);
        return false;
      }
    return true;
  }
  bool SamePartial(const char* name,long double result,long double reference) const {
    if(OwnedField::Layout::SameBits(result,reference)) return true;
    std::fprintf(stderr,"ECSIM_OWNED_OPERATOR_MISMATCH rank=%d step=%llu value=%s owned=%La stage2=%La\n",
                 ThisThread,report.step+1,name,result,reference);
    return false;
  }
  void ShadowVerdict(bool same,int checks) const {
    ownedLayout->shadowChecks+=checks;
    OwnedField::CheckAll(same,"ECSIM_OWNED_OPERATOR_MISMATCH",MPI_GLOBAL_COMMUNICATOR);
  }
  void HoldLeaves(const Values& full,Values& out) const {
    Poison(out,full.size());
    for(auto l:ownedLayout->heldLeaves) std::copy_n(full.data()+3*l,3,out.data()+3*l);
  }
  void HoldMasters(const Values& full,const OwnedField::Items& masters,Values& out) const {
    Poison(out,full.size());
    for(auto i:masters) std::copy_n(full.data()+3*i,3,out.data()+3*i);
  }

  // Start of the step (Deposit, before the projection): gather e and b,
  // check the ghosts, and form the stage-2 nodal B and interface totals.
  // The stage-2 Prepare writes every interface centre and total; they are
  // saved, then poisoned before the owned PrepareInterface. Collective.
  void WitnessState() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    layout.GatherOwned(e,false,reference.e);
    layout.GatherOwned(b,true,reference.b);
    const bool same=SameOn("ghost_e",e,reference.e,layout.touched,3) &&
                    SameOn("ghost_b",b,reference.b,layout.heldLeaves,3);
    reference.nodal=magneticGather.Prepare(fieldPartition->MagneticNodes(mesh,reference.b),reference.b,
                                           settings.magnetic);
    reference.totals.resize(magneticGather.InterfaceCount());
    for(std::size_t i=0;i<reference.totals.size();++i) reference.totals[i]=magneticGather.Total(i);
    magneticGather.PoisonInterface();
    ShadowVerdict(same,2);
  }
  // Design 7.1: nodal B on T and the interface totals read by L.
  void WitnessMagnetic() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    bool same=SameOn("nodal_b",store.nodal,reference.nodal,layout.touched,3);
    for(auto i:layout.interface.totals)
      if(same && std::memcmp(magneticGather.Total(i).data(),reference.totals[i].data(),3*sizeof(double))!=0) {
        std::fprintf(stderr,"ECSIM_OWNED_OPERATOR_MISMATCH rank=%d step=%llu value=interface_total item=%zu "
                     "owned=%a stage2=%a\n",ThisThread,report.step+1,i,magneticGather.Total(i)[0],
                     reference.totals[i][0]);
        same=false;
      }
    ShadowVerdict(same,2);
  }
  // Design 7.3: j0 on M after P2 against OrderedSum::Sum of the same local
  // deposit (local: before the fold, zero outside T). Then j0 is poisoned
  // outside M (G holds local partials after the fold).
  void WitnessSource(Values local) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    orderedSum->Sum(local.data(),3);
    reference.j0=std::move(local);
    const bool same=SameOn("j0",preparedSource,reference.j0,ownedLayout->masters,3);
    Values held;
    HoldMasters(preparedSource,ownedLayout->masters,held);
    preparedSource.swap(held);
    ShadowVerdict(same,1);
  }
  // Design 7.4 and 7.5: f on M, f/sqrt(V) on F and the rhs-scale partial.
  void WitnessRhs() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    reference.f=V::Axpy(V::Axpy(Mass(reference.e),half,fieldPartition->Transpose(reference.b)),-fourPi*half,
                        reference.j0);
    reference.scaled=Restrict(reference.f,true);
    const bool same=SameOn("f",store.f,reference.f,layout.masters,3) &&
        SameOn("scaled_rhs",store.scaled,reference.scaled,layout.freeOwned,1) &&
        SamePartial("rhs_scale",layout.FreeDot(store.scaled,store.scaled),
                    layout.FreeDot(reference.scaled,reference.scaled));
    ShadowVerdict(same,3);
  }
  // Design 7.7: mid on T (owner value plus +0, then P1) against
  // ExpandOwned and the MPI_SUM Allreduce of the same solve result.
  void WitnessMid(const Values& midpointRows) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    reference.mid=rows->ExpandOwned(midpointRows);
    Sum(reference.mid);
    ShadowVerdict(SameOn("mid",mid,reference.mid,ownedLayout->touched,3),1);
  }
  // Design 7.8 and 7.9: curl on L and H; K mid on M (G poisoned after P2).
  void WitnessCurlResponse() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    reference.curl=fieldPartition->Curl(*packedCurl,reference.mid);
    reference.response=Response(reference.mid,false);
    for(auto i:layout.ghostMasters) std::fill_n(store.response.data()+3*i,3,std::numeric_limits<double>::quiet_NaN());
    const bool same=SameOn("curl_mid",store.curl,reference.curl,layout.heldLeaves,3) &&
                    SameOn("k_mid",store.response,reference.response,layout.masters,3);
    ShadowVerdict(same,2);
  }
  // Design 7.10: applied on M (the stage-2 apply with the given curl and
  // response, and the radiation closure).
  void WitnessApplied() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    reference.applied=V::Axpy(V::Axpy(Mass(reference.mid),half*half,fieldPartition->Transpose(reference.curl)),
                              fourPi*half,reference.response);
    if(radiation) {
      const auto& diag=radiation->Diagonal();
      for(std::size_t i=0;i<reference.applied.size();++i) reference.applied[i]+=(half*diag[i])*reference.mid[i];
    }
    ShadowVerdict(SameOn("applied",store.applied,reference.applied,ownedLayout->masters,3),1);
  }
  // Design 7.11: the residual on M, the scaled residual on F and the
  // residual-norm partial.
  void WitnessResidual() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    reference.residual=C::Diff(reference.applied,reference.f);
    reference.sr=Restrict(reference.residual,true);
    const bool same=SameOn("residual",store.applied,reference.residual,layout.masters,3) &&
        SameOn("scaled_residual",store.sr,reference.sr,layout.freeOwned,1) &&
        SamePartial("residual_norm",layout.FreeDot(store.sr,store.sr),layout.FreeDot(reference.sr,reference.sr));
    ShadowVerdict(same,3);
  }
  // Design 7.12 and 7.13 (before the swap): en on T, bn on L and H, jmid on
  // M; the work, residual-work, energy and face-work partials; then S3 on
  // the stage-2 vectors (CheckOwnerSums, the owned totals against the
  // sequential sums within the rounding bound).
  void WitnessUpdate(long double rhsSquares,long double residualSquares,const long double* totals) {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto& layout=*ownedLayout;
    reference.en=V::Axpy(C::Diff(reference.mid,reference.e),1.,reference.mid);
    reference.bn=V::Axpy(reference.b,-dt,reference.curl);
    reference.jmid=V::Axpy(reference.j0,1.,reference.response);
    bool same=SameOn("en",store.en,reference.en,layout.touched,3) &&
              SameOn("bn",store.bn,reference.bn,layout.heldLeaves,3) &&
              SameOn("jmid",preparedSource,reference.jmid,layout.masters,3) &&
              SamePartial("work",layout.MasterDot(mid,preparedSource),layout.MasterDot(reference.mid,reference.jmid)) &&
              SamePartial("residual_work",layout.MasterDot(mid,store.applied),
                          layout.MasterDot(reference.mid,reference.residual)) &&
              SamePartial("field_energy",layout.Energy(mesh,store.en,e,store.bn,b),
                          layout.Energy(mesh,reference.en,reference.e,reference.bn,reference.b));
    if(radiation) {
      const auto faces=radiation->WorkPartial(mid,layout.masters);
      const auto stage2=radiation->WorkPartial(reference.mid,layout.masters);
      for(int face=0;face<6;++face) same=same && SamePartial("face_work",faces[face],stage2[face]);
    }
    ShadowVerdict(same,7);
    CheckOwnerSums(reference.scaled,rhsSquares,reference.sr,residualSquares,reference.mid,reference.jmid,
                   reference.residual,reference.en,reference.bn,reference.e,reference.b,totals);
  }
  // Design 7.13: max|E| and max|B| against the stage-2 loops over the full
  // stage-2 en and bn.
  void WitnessMaxima() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    double maxima[2]{0.,0.};
    for(double value:reference.en) maxima[0]=std::max(maxima[0],std::abs(value));
    for(double value:reference.bn) maxima[1]=std::max(maxima[1],std::abs(value));
    const bool same=std::memcmp(&maxima[0],&maxE,sizeof(double))==0 && std::memcmp(&maxima[1],&maxB,sizeof(double))==0;
    if(!same)
      std::fprintf(stderr,"ECSIM_OWNED_OPERATOR_MISMATCH rank=%d step=%llu value=maxima owned=%a,%a stage2=%a,%a\n",
                   ThisThread,report.step+1,maxE,maxB,maxima[0],maxima[1]);
    ShadowVerdict(same,1);
  }

  // The transpose of the corner trace P sends each staged cell value
  // to its incident masters. Each master has one writer. Its route lists
  // the same cell/corner terms in the same order as the serial scatter.
  void ScatterStagedCorners(Values& result) const {
    BoundedOpenMP::For(mesh.nodes.size(),fieldThreads,[&](std::size_t master,int) {
      for(auto k=cornerScatter.offsets[master];k<cornerScatter.offsets[master+1];++k) {
        const auto& entry=cornerScatter.entries[k];
        const auto& value=stagedCorners[entry.cell][entry.corner];
        for(int d=0;d<3;++d) result[3*master+d]+=entry.weight*value[d];
      }
    });
  }

  template<class SampleAt>
  bool DepositCell(Cell& cell,const Values& nodalB,CornerVectors& j,const SampleAt& sampleAt) {
    // Deposition at the same stored position and old B that the production
    // mover will use. With a=dt*q/(2*m) and R=(I-a (· × B_old))^{-1},
    // J(E_0+e_m) = sum H^T qW R(v + a H E_0) + K e_m,
    // K = sum H^T qW a R H. H is trilinear CIC composed with the
    // hanging-node trace. The motional field is a constant lift E_0.
    // A magnetic guide is added only to the force. Its background wall
    // contribution is prescribed, so Ampère advances the perturbations.
    cell.response={};
    const auto& leaf=leaves[cell.leaf];
    const auto& corners=mesh.CornerTrace(cell.leaf);
    CornerVectors vertexB{},vertexDrift{},vertexMotional{};
    j={};
    for(unsigned c=0;c<8;++c)
      vertexB[c]=N::Operator::Gather(corners[c],nodalB);
    if(comoving) for(unsigned c=0;c<8;++c) {
      vertexDrift[c]=N::Operator::Gather(corners[c],comoving->velocity);
      vertexMotional[c]=N::Operator::Gather(corners[c],comoving->motional);
    }
    // A fine and a coarse cell can share a geometric vertex but sample
    // different old B there. Use the value for THIS leaf both in the
    // particle rotation and in E_u = -U x B (Gaussian NORM, c = 1).
    // Form the cross product before interpolating to the particle.
    // H(U x B) generally differs from (H U) x (H B). Using the old
    // master motional field here would mix two magnetic reconstructions
    // in the same relative-current source. In laboratory mode only B
    // changes. The mover reuses sample.b after solving for midpoint E.
    if(magneticGather.InterfaceCount()) for(unsigned c=0;c<8;++c) {
      if(const auto* field=magneticGather.InterfaceField(cell.leaf,c)) {
        vertexB[c]=*field;
        if(comoving) {
          const auto cross=P::Cross(vertexDrift[c],*field);
          for(int d=0;d<3;++d) vertexMotional[c][d]=-cross[d];
        }
      }
    }
    for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p)) {
      auto* slot=sampleAt(p);
      if(!slot) return false;
      auto& sample=*slot;
      PB::GetX(sample.position.data(),p);
      Vec v{},relative{};
      const auto local=LocalPosition(sample.position);
      PB::GetV(v.data(),p);
      for(int d=0;d<3;++d) {
        relative[d]=(local[d]/tick-leaf.lower[d])/leaf.width;
        if(!(relative[d]>=-1e-12 && relative[d]<=1.+1e-12)) return false;
      }
      std::array<double,8> shape{};
      for(unsigned c=0;c<8;++c) {
        shape[c]=N::CIC(relative,c);
        for(int d=0;d<3;++d) {
          sample.b[d]+=shape[c]*vertexB[c][d];
          if(comoving) {
            sample.drift[d]+=shape[c]*vertexDrift[c][d];
            sample.motional[d]+=shape[c]*vertexMotional[c][d];
          }
        }
      }
      const int spec=PB::GetI(p);
      const auto units=Units::ParticleChargeMass(spec);
      const double w=cell.block->block->GetLocalParticleWeight(spec)*
                     PB::GetIndividualStatWeightCorrection(p);
      if(!(std::isfinite(w) && w>0. && std::isfinite(units.qGaussian) &&
           std::isfinite(units.mGaussian) && units.mGaussian>0.)) return false;
      const double a=half*units.qGaussian/units.mGaussian;
      const double qw=units.qGaussian*w;
      Vec t=sample.b;
      for(int d=0;d<3;++d) {
        t[d]*=a;
        v[d]+=a*settings.electric[d];
        // Grid current is relative to the inferred flow. Because the
        // linear unknown is e=E-E_reference, the affine source is
        // H^T qW R[v-HU+a H(E_reference-E_motional)]. This retains
        // the same K and field operator. No bulk-advection current
        // has been restored in this comparison arm.
        if(comoving) v[d]-=sample.drift[d]+a*sample.motional[d];
      }
      const Vec source=P::Rotate(v,t);
      Tensor response{};
      for(int d=0;d<3;++d) {
        Vec basis{};
        basis[d]=qw*a;
        response[d]=P::Rotate(basis,t);
      }
      // For each leaf, cache its 36 unordered shape products times
      // the full 3-by-3 (generally nonsymmetric) rotation tensor.
      // The factor H_a H_b is symmetric in the two corner numbers,
      // while no symmetry is assumed between Cartesian components.
      unsigned pair=0;
      for(unsigned i=0;i<8;++i) {
        for(int d=0;d<3;++d) j[i][d]+=shape[i]*qw*source[d];
        for(unsigned k=0;k<=i;++k) {
          const double shapeProduct=shape[i]*shape[k];
          auto& block=cell.response[pair++];
          for(int col=0;col<3;++col)
            for(int row=0;row<3;++row) block[col][row]+=shapeProduct*response[col][row];
        }
      }
    }
    return true;
  }

  void Deposit(Values& current) {
    // Refresh once per old field, before deriving the comoving background
    // or starting worker threads. The cell-centred b remains unmodified.
    // field_partition = owned (design 7.1): nodal B on T and the interface
    // totals read by L, into persistent storage.
    Values projected;
    if(ownedDrift) {
      if(StorageWitness()) WitnessState();
      Measure(BoundedOpenMP::Phase::MagneticProjection,[&]{
        ownedLayout->NodalB(mesh,b,settings.magnetic,store.nodal);
        magneticGather.PrepareInterface(ownedLayout->interface,b,settings.magnetic);
      });
      if(StorageWitness()) WitnessMagnetic();
    } else projected=Measure(BoundedOpenMP::Phase::MagneticProjection,[&]{
      if(!fieldPartition) return magneticGather.Prepare(mesh,b,settings.magnetic);
      // Collective: Deposit runs on every rank (its source sum is an Allreduce).
      auto nodal=fieldPartition->MagneticNodes(mesh,b);
      if(StorageWitness()) CheckStorageBits(nodal,mesh.MagneticNodes(b),"magnetic_nodes");
      return magneticGather.Prepare(std::move(nodal),b,settings.magnetic);
    });
    const Values& nodalB=ownedDrift ? store.nodal : projected;
    if(comoving) PrepareDrift(nodalB);
    SaveResponseInputs(nodalB);
    {
      BoundedOpenMP::Timer deposition(BoundedOpenMP::Phase::ParticleDeposit);
      samples.clear();
      sampleById.clear();
      dispatched=0;
      if(threadDeposit) {
        // Freeze the slot order using a per-cell count and one prefix sum.
        // Workers evaluate the same particle rotation into disjoint slices.
        // Only the initiating thread inserts particle keys in the mover map.
        std::vector<long> weights(owned.size(),1);
        BoundedOpenMP::For(owned.size(),fieldThreads,[&](std::size_t index,int) {
          const auto& cell=owned[index];
          for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p))
            ++weights[index];
        });
        for(std::size_t i=0;i<owned.size();++i) sampleOffset[i+1]=sampleOffset[i]+weights[i]-1;
        samples.resize(sampleOffset.back());
        std::vector<int> ranges;
        PIC::OpenMP::ContiguousPartition(weights,fieldThreads,ranges);
        std::vector<int> bad(fieldThreads);
        BoundedOpenMP::For(std::size_t(fieldThreads),fieldThreads,[&](std::size_t range,int) {
          for(int i=ranges[range];i<ranges[range+1];++i) {
            auto slot=sampleOffset[i];
            const auto at=[&](long) -> Particle* {
              return slot<sampleOffset[i+1] ? &samples[slot++] : nullptr;
            };
            if(!DepositCell(owned[i],nodalB,stagedCorners[i],at) || slot!=sampleOffset[i+1])
              bad[range]=1;
          }
        });
        Check(std::none_of(bad.begin(),bad.end(),[](int value){return value!=0;}),
              "ECSIM_BOUNDED_DEPOSIT_INVALID_PARTICLE_OR_COUNT");
        for(std::size_t i=0;i<owned.size();++i) {
          const auto& cell=owned[i];
          auto slot=sampleOffset[i];
          for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p))
            Check(sampleById.emplace(p,slot++).second,"nodal wind: duplicate launched particle");
          Check(slot==sampleOffset[i+1],"ECSIM_BOUNDED_DEPOSIT_PARTICLE_LIST_CHANGED");
        }
        ScatterStagedCorners(current);
      } else {
        for(std::size_t i=0;i<owned.size();++i) {
          auto& cell=owned[i];
          CornerVectors j{};
          const auto at=[&](long p) {
            auto& sample=samples.emplace_back();
            Check(sampleById.emplace(p,samples.size()-1).second,"nodal wind: duplicate launched particle");
            return &sample;
          };
          Check(DepositCell(cell,nodalB,j,at),"ECSIM_BOUNDED_DEPOSIT_INVALID_PARTICLE_OR_COUNT");
          sampleOffset[i+1]=samples.size();
          const auto& corners=mesh.CornerTrace(cell.leaf);
          for(unsigned c=0;c<8;++c) N::Operator::Scatter(corners[c],j[c],1.,current);
        }
      }
    }
    if(ownedDrift) {
      // field_partition = owned (design 7.3): P2 of j0, valid on M. The
      // witness checks the deposit's support on its zero-filled vector and
      // keeps the local deposit for the stage-2 ordered sum.
      Values local;
      if(StorageWitness()) {
        Check(orderedSum->CoversSupport(current.data(),3),"ECSIM_BOUNDED_ORDERED_SUM_SUPPORT");
        local=current;
      }
      Measure(BoundedOpenMP::Phase::SourceSum,[&]{ownedLayout->fold.Apply(current.data(),3,ownedLayout->comm);});
      if(StorageWitness()) WitnessSource(std::move(local));
    } else Measure(BoundedOpenMP::Phase::SourceSum,[&]{
      if(!orderedSum) return Sum(current);
      if(StorageWitness())
        Check(orderedSum->CoversSupport(current.data(),3),"ECSIM_BOUNDED_ORDERED_SUM_SUPPORT");
      const bool shadow=StorageWitness() && ownedLayout;
      Values local=shadow ? current : Values{};
      orderedSum->Sum(current.data(),3);
      if(shadow) ownedLayout->ShadowFold(std::move(local),current.data(),3);
    });
    if(BoundedOpenMP::Hybrid()) {
      if(samples.size()>claimCapacity) {
        claims=std::make_unique<std::atomic<unsigned char>[]>(samples.size());
        claimCapacity=samples.size();
      }
      invalidClaim.store(false,std::memory_order_relaxed);
      for(std::size_t i=0;i<samples.size();++i) claims[i].store(0,std::memory_order_relaxed);
    }
  }

  CornerVectors CellResponse(const Cell& cell,const Values& v) const {
    const auto& corners=mesh.CornerTrace(cell.leaf);
    CornerVectors field{},out{};
    for(unsigned i=0;i<8;++i) field[i]=N::Operator::Gather(corners[i],v);
    unsigned pair=0;
    for(unsigned i=0;i<8;++i) {
      for(unsigned j=0;j<=i;++j) {
        const auto& a=cell.response[pair++];
        for(int col=0;col<3;++col)
          for(int row=0;row<3;++row) out[i][row]+=a[col][row]*field[j][col];
        if(i!=j)
          for(int col=0;col<3;++col)
            for(int row=0;row<3;++row) out[j][row]+=a[col][row]*field[i][col];
      }
    }
    return out;
  }

  Values Response(const Values& v,bool allowThreads=true) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Response);
    Values result(e.size());
    if(allowThreads && !rows && threadOperator) {
      // A full cell response has one writer. Its 36 unordered corner
      // pair blocks encode a symmetric pair of corner indices and a
      // generally nonsymmetric Cartesian particle-rotation response.
      BoundedOpenMP::For(owned.size(),fieldThreads,[&](std::size_t index,int) {
        stagedCorners[index]=CellResponse(owned[index],v);
      });
      ScatterStagedCorners(result);
    } else {
      for(const auto& cell:owned) {
        const auto out=CellResponse(cell,v);
        const auto& corners=mesh.CornerTrace(cell.leaf);
        for(unsigned c=0;c<8;++c) N::Operator::Scatter(corners[c],out[c],1.,result);
      }
    }
    {
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::ResponseSum);
      if(!orderedSum) Sum(result);
      else {
        if(StorageWitness())
          Check(orderedSum->CoversSupport(result.data(),3),"ECSIM_BOUNDED_ORDERED_SUM_SUPPORT");
        const bool shadow=StorageWitness() && ownedLayout;
        Values local=shadow ? result : Values{};
        orderedSum->Sum(result.data(),3);
        if(shadow) ownedLayout->ShadowFold(std::move(local),result.data(),3);
      }
    }
    return result;
  }

  // field_sums = owner. |owner - sequential| for two summation orders of n
  // terms t_i formed by the same expression: at most 2(n-1) u_ld sum|t_i|
  // (u_ld = 2^-64) plus 2 u_ld (|owner|+|sequential|) for the final
  // operations, plus u_d (|owner|+|sequential|) (u_d = 2^-53) when both are
  // rounded to double (design version 3, test S3).
  static bool WithinSumBound(long double owner,long double sequential,long double absolute,
                             std::size_t terms,bool rounded) {
    const long double uld=std::numeric_limits<long double>::epsilon()/2;
    const long double ud=std::numeric_limits<double>::epsilon()/2;
    const long double size=std::abs(owner)+std::abs(sequential);
    const long double bound=2*static_cast<long double>(terms>0 ? terms-1 : 0)*uld*absolute+
                            (2*uld+(rounded ? ud : 0.L))*size;
    return std::abs(owner-sequential)<=bound;
  }

  static long double AbsoluteDot(const Values& a,const Values& b) {
    long double result=0.;
    for(std::size_t i=0;i<a.size();++i) result+=std::abs(static_cast<long double>(a[i])*b[i]);
    return result;
  }

  long double AbsoluteEnergy(const Values& en,const Values& bn) const {return AbsoluteEnergy(en,bn,e,b);}
  long double AbsoluteEnergy(const Values& en,const Values& bn,const Values& oldE,const Values& oldB) const {
    long double result=0.;
    for(std::size_t i=0;i<oldE.size();++i)
      result+=std::abs(static_cast<long double>(en[i]-oldE[i])*mesh.volume[i]*(en[i]+oldE[i]));
    for(std::size_t i=0;i<oldB.size();++i)
      result+=std::abs(static_cast<long double>(bn[i]-oldB[i])*mesh.CellVolume(i/3)*(bn[i]+oldB[i]));
    return result;
  }

  // S3 and S4 at setup, in every field_sums = owner run. S3: each owner sum
  // against the code's sequential sum on synthetic sign-mixed vectors of
  // wide dynamic range (replicated, so the sequential sum is local), within
  // WithinSumBound. S4: every partial is bitwise unchanged (10 value bytes)
  // when all non-owned entries are NaN, so it reads owned entries only.
  void OwnerSumSelfTest() {
    const auto synthetic=[](std::size_t n,double phase) {
      Values v(n);
      for(std::size_t i=0;i<n;++i) v[i]=std::sin(1.618*double(i)+phase)*std::ldexp(1.,int(i%41)-20);
      return v;
    };
    // e and b are still zero here; FieldEnergyChange reads them.
    const Values x=synthetic(e.size(),.3),y=synthetic(e.size(),.9),bn=synthetic(b.size(),.5);
    const Values p=synthetic(free.size(),.1),q=synthetic(free.size(),.7);
    const auto partials=[&](const Values& xs,const Values& ys,const Values& eOld,const Values& bNew,
                            const Values& bOld,const Values& ps,const Values& qs,long double* s) {
      s[0]=ownedLayout->FreeDot(ps,qs);
      s[1]=ownedLayout->FreeDot(ps,ps);
      s[2]=ownedLayout->MasterDot(xs,ys);
      s[3]=ownedLayout->Energy(mesh,xs,eOld,bNew,bOld);
      std::array<long double,6> faces{};
      if(radiation) faces=radiation->WorkPartial(xs,ownedLayout->masters);
      std::copy(faces.begin(),faces.end(),s+4);
    };
    long double s[10],masked[10];
    partials(x,y,e,bn,b,p,q,s);
    // S4: NaN outside the owned entries.
    const double nan=std::numeric_limits<double>::quiet_NaN();
    std::vector<char> masterOwned(e.size()),leafOwned(b.size()),freeOwned(free.size());
    for(auto i:ownedLayout->masterDofs) masterOwned[i]=1;
    for(auto i:ownedLayout->leafDofs) leafOwned[i]=1;
    for(auto k:ownedLayout->freeOwned) freeOwned[k]=1;
    const auto mask=[&](Values v,const std::vector<char>& keep) {
      for(std::size_t i=0;i<v.size();++i) if(!keep[i]) v[i]=nan;
      return v;
    };
    partials(mask(x,masterOwned),mask(y,masterOwned),mask(e,masterOwned),mask(bn,leafOwned),mask(b,leafOwned),
             mask(p,freeOwned),mask(q,freeOwned),masked);
    bool exact=true;
    for(int k=0;k<10;++k) exact=exact && OwnedField::Layout::SameBits(s[k],masked[k]);
    OwnedField::CheckAll(exact,"ECSIM_OWNER_SUM_READS_NON_OWNED",MPI_GLOBAL_COMMUNICATOR);
    ownedLayout->Combine(s,10);
    bool ok=WithinSumBound(static_cast<double>(s[0]),C::Dot(p,q),AbsoluteDot(p,q),p.size(),true) &&
            WithinSumBound(static_cast<double>(s[1]),C::Dot(p,p),AbsoluteDot(p,p),p.size(),true) &&
            WithinSumBound(static_cast<double>(s[2]),C::Dot(x,y),AbsoluteDot(x,y),x.size(),true) &&
            WithinSumBound(s[3]/(2*fourPi),FieldEnergyChange(x,bn),AbsoluteEnergy(x,bn)/(2*fourPi),
                           e.size()+b.size(),false);
    if(radiation) {
      const auto sequential=radiation->Work(x,1.);
      const auto absolute=radiation->WorkAbsolute(x);
      for(int face=0;face<6;++face)
        ok=ok && WithinSumBound(s[4+face]*1.,sequential[face],absolute[face],radiation->TermsPerFace(),false);
    }
    OwnedField::CheckAll(ok,"ECSIM_OWNER_SUM_BOUND",MPI_GLOBAL_COMMUNICATOR);
    if(!ThisThread)
      std::printf("ECSIM_BOUNDED_OWNER_SUMS_V1 ranks=%d sums=rhs_scale,residual_norm,work,residual_work,"
                  "field_energy,face_work radiation=%d s3=bounded s4=exact\n",PIC::nTotalThreads,int(bool(radiation)));
  }

  // S3 on the real vectors, every step of a witness run: full replicated
  // vectors (field_partition = distributed), or the stage-2 copies of the
  // owned-step witness. oldE and oldB are the fields before the update.
  void CheckOwnerSums(const Values& scaledRhs,long double rhsSquares,const Values& sr,long double residualSquares,
                      const Values& mid,const Values& jmid,const Values& residual,const Values& en,
                      const Values& bn,const Values& oldE,const Values& oldB,const long double* totals) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    bool ok=WithinSumBound(static_cast<double>(rhsSquares),C::Dot(scaledRhs,scaledRhs),
                           AbsoluteDot(scaledRhs,scaledRhs),scaledRhs.size(),true) &&
            WithinSumBound(static_cast<double>(residualSquares),C::Dot(sr,sr),AbsoluteDot(sr,sr),sr.size(),true) &&
            WithinSumBound(static_cast<double>(totals[0]),C::Dot(mid,jmid),AbsoluteDot(mid,jmid),mid.size(),true) &&
            WithinSumBound(static_cast<double>(totals[1]),C::Dot(mid,residual),AbsoluteDot(mid,residual),
                           mid.size(),true) &&
            WithinSumBound(totals[2]/(2*fourPi),FieldEnergyChange(en,bn,oldE,oldB),
                           AbsoluteEnergy(en,bn,oldE,oldB)/(2*fourPi),oldE.size()+oldB.size(),false);
    if(radiation) {
      const auto sequential=radiation->Work(mid,dt/fourPi);
      const auto absolute=radiation->WorkAbsolute(mid);
      for(int face=0;face<6;++face)
        ok=ok && WithinSumBound(totals[3+face]*(dt/fourPi),sequential[face],absolute[face]*(dt/fourPi),
                                radiation->TermsPerFace(),false);
    }
    OwnedField::CheckAll(ok,"ECSIM_OWNER_SUM_BOUND",MPI_GLOBAL_COMMUNICATOR);
  }

  long double FieldEnergyChange(const Values& en,const Values& bn) const {return FieldEnergyChange(en,bn,e,b);}
  // The same with explicit old fields (the owned-step witness passes the
  // gathered stage-2 copies).
  long double FieldEnergyChange(const Values& en,const Values& bn,const Values& oldE,const Values& oldB) const {
    long double change=0;
    for(std::size_t i=0;i<oldE.size();++i)
      change+=static_cast<long double>(en[i]-oldE[i])*mesh.volume[i]*(en[i]+oldE[i]);
    for(std::size_t i=0;i<oldB.size();++i)
      change+=static_cast<long double>(bn[i]-oldB[i])*mesh.CellVolume(i/3)*(bn[i]+oldB[i]);
    return change/(2*fourPi);
  }

  // ---------------------------------------------------------------------
  // Wall-treatment library: relaxation (sponge) layer (experimental, added
  // 2026-12-28; settings in bounded_composite_nodal.h). Built once from the
  // free masters; applied after the field update and its energy audit, so
  // the audit of each step sees the fields that step started from.
  std::vector<std::pair<std::size_t,double>> relaxNodes;   // master, w(d)=((N-d)/N)^2
  double relaxWidth=0.;                                    // base-cell width h (Gaussian NORM length)
  long double relaxRemoved=0.L;                            // cumulative removed field energy

  // Field energy sum(D e^2 + V_B b^2)/(8 pi) of full perturbation vectors.
  long double FieldEnergy(const Values& ev,const Values& bv) const {
    long double sum=0;
    for(std::size_t i=0;i<ev.size();++i) sum+=static_cast<long double>(mesh.volume[i])*ev[i]*ev[i];
    for(std::size_t i=0;i<bv.size();++i) sum+=static_cast<long double>(mesh.CellVolume(i/3))*bv[i]*bv[i];
    return sum/(2*fourPi);
  }

  // One explicit magnetic-diffusion increment of the sponge: dt L(eta J) with
  // J = L^T V_B b / D on the listed masters, eta = relaxMagnetic w h^2 / dt.
  // Uses the unpacked operators (identical on every rank, no MPI).
  Values RelaxationIncrement(const Values& bv) const {
    const auto weak=mesh.CurlTranspose(bv);
    Values eta(e.size(),0.);
    const double scale=settings.relaxMagnetic*relaxWidth*relaxWidth/dt;
    for(const auto& [n,w]:relaxNodes) for(int d=0;d<3;++d)
      eta[3*n+d]=scale*w*weak[3*n+d]/mesh.volume[3*n+d];
    auto increment=mesh.Curl(eta);
    for(auto& value:increment) value*=dt;
    return increment;
  }

  void BuildRelaxation(int baseWidth) {
    const int layers=settings.relaxLayers;
    Check(layers>0 && settings.relaxFaces && !(settings.relaxFaces&~63u) && baseWidth>0 &&
          settings.relaxElectric>=0. && settings.relaxElectric<=1. &&
          settings.relaxMagnetic>=0. && settings.relaxMagnetic<=.1,"wall relaxation: invalid settings");
    relaxWidth=tick*baseWidth;
    std::vector<bool> isFree(mesh.nodes.size());
    for(auto index:free) isFree[index/3]=true;
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
      if(!isFree[n]) continue;          // fixed wall masters keep e = 0 and get no eta
      double w=0.;
      for(int face=0;face<6;++face) if((settings.relaxFaces>>face)&1u) {
        const int axis=face/2;
        const int ticks=(face&1) ? wallTick-mesh.nodes[n][axis] : mesh.nodes[n][axis];
        const double d=double(ticks)/baseWidth;
        if(d<layers) w=std::max(w,std::pow((layers-d)/layers,2));
      }
      if(w>0.) relaxNodes.emplace_back(n,w);
    }
    // Largest eigenvalue of the diffusion step A b = RelaxationIncrement(b),
    // self-adjoint in the magnetic energy norm: 30 power iterations from a
    // fixed start vector. The explicit step damps every mode for lambda <= 2;
    // require lambda <= 1 (monotone damping).
    double lambda=0.;
    if(settings.relaxMagnetic>0.) {
      Values x(b.size());
      for(std::size_t i=0;i<x.size();++i) x[i]=std::sin(1.e-3*double(i*i%104729)+.37*double(i));
      const auto norm=[&](const Values& v) {
        long double s=0; for(std::size_t i=0;i<v.size();++i) s+=static_cast<long double>(mesh.CellVolume(i/3))*v[i]*v[i];
        return static_cast<double>(std::sqrt(s));
      };
      double length=norm(x);
      for(auto& v:x) v/=length;
      for(int iteration=0;iteration<30;++iteration) {
        auto y=RelaxationIncrement(x);
        long double rayleigh=0;
        for(std::size_t i=0;i<x.size();++i) rayleigh+=static_cast<long double>(mesh.CellVolume(i/3))*x[i]*y[i];
        lambda=static_cast<double>(rayleigh);
        length=norm(y);
        if(!(length>0.)) break;
        for(std::size_t i=0;i<y.size();++i) x[i]=y[i]/length;
      }
      Check(std::isfinite(lambda) && lambda<=1.,"wall relaxation: diffusion step exceeds its stability limit");
    }
    if(!ThisThread)
      std::printf("ECSIM_WALL_RELAX_V1 faces=%u layers=%d layer_nodes=%zu electric=%.17g magnetic=%.17g "
                  "width=%.17g diffusion_lambda_max=%.17g\n",settings.relaxFaces,layers,relaxNodes.size(),
                  settings.relaxElectric,settings.relaxMagnetic,relaxWidth,lambda);
  }

  // e and b hold the new fields; every rank holds the same full vectors in
  // the replicated and distributed partitions, so this is rank-local.
  void ApplyRelaxation() {
    const long double before=FieldEnergy(e,b);
    if(settings.relaxElectric>0.)
      for(const auto& [n,w]:relaxNodes) for(int d=0;d<3;++d) e[3*n+d]*=1.-settings.relaxElectric*w;
    if(settings.relaxMagnetic>0.) {
      const auto increment=RelaxationIncrement(b);
      for(std::size_t i=0;i<b.size();++i) b[i]-=increment[i];
    }
    const long double after=FieldEnergy(e,b);
    Check(std::isfinite(static_cast<double>(after)) &&
          after<=before+64*std::numeric_limits<double>::epsilon()*before,
          "wall relaxation: field energy increased");
    relaxRemoved+=before-after;
    if(!ThisThread)
      std::printf("ECSIM_WALL_RELAX_STEP %llu %.17Lg %.17Lg %.17Lg\n",
                  static_cast<unsigned long long>(report.step+1),before-after,relaxRemoved,after);
  }
  // ---------------------------------------------------------------------

  using AuditTerms=std::array<long double,Count>;

  AuditTerms GatherMoverFields(const Cell& cell,long p,Particle& sample,
                               std::vector<double>* scratch=nullptr) {
    AuditTerms work{};
    sample.midpointE={};
    VisitShape(cell.leaf,LocalPosition(sample.position),[&](std::size_t node,double shape) {
      for(int d=0;d<3;++d) sample.midpointE[d]+=shape*mid[3*node+d];
    },scratch);
    const auto perturbation=sample.midpointE;
    for(int d=0;d<3;++d) sample.midpointE[d]+=settings.electric[d];
    if(comoving) {
      // The actual mover still uses total E. Check the independently
      // sampled current against the solve's cached transpose action.
      // At each marker J_lab-J_rel has velocity factor
      // R[H U + a H E_motional]. It equals H U for uniform U and B.
      const int spec=PB::GetI(p);
      const auto unit=Units::ParticleChargeMass(spec);
      const double a=half*unit.qGaussian/unit.mGaussian;
      const double qw=unit.qGaussian*cell.block->block->GetLocalParticleWeight(spec)*
                      PB::GetIndividualStatWeightCorrection(p);
      Vec v{},shift=sample.drift,t=sample.b;
      PB::GetV(v.data(),p);
      for(int d=0;d<3;++d) {
        v[d]+=a*sample.midpointE[d];
        shift[d]+=a*sample.motional[d];
        t[d]*=a;
      }
      const auto lab=P::Rotate(v,t),gap=P::Rotate(shift,t);
      Vec rel{};
      for(int d=0;d<3;++d) rel[d]=lab[d]-gap[d];
      work[PerturbationRelative]=dt*qw*P::Inner(perturbation,rel);
      work[LaboratoryWork]=dt*qw*P::Inner(sample.midpointE,lab);
      work[ShiftWork]=dt*qw*P::Inner(sample.midpointE,gap);
      for(int d=0;d<3;++d) work[ShiftX+d]=qw*gap[d];
      work[Charge]=qw;
    }
    return work;
  }

  void SetMoverFields() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::MoverFields);
    currentAudit={};
    const auto accumulate=[&](const AuditTerms& terms) {
      for(std::size_t i=0;i<terms.size();++i) currentAudit[i]+=terms[i];
    };
    if(threadGather) {
      struct Item {std::size_t cell, sample; long slot;};
      // Retain per-marker terms for just one batch. Reducing worker sums
      // would change the long-double accumulation, so replay each marker
      // in original order after the workers publish the sampled fields.
      constexpr std::size_t batchSize=16384;
      std::vector<Item> batch;
      std::vector<AuditTerms> terms(batchSize);
      batch.reserve(batchSize);
      const auto flush=[&] {
        std::atomic<bool> bad{false};
        BoundedOpenMP::For(batch.size(),fieldThreads,[&](std::size_t i,int worker) {
          const auto& item=batch[i];
          try {
            terms[i]=GatherMoverFields(owned[item.cell],item.slot,samples[item.sample],
                &gatherScratch[worker]);
          } catch(const std::exception&) {
            bad.store(true,std::memory_order_relaxed);
          }
        });
        Check(!bad.load(std::memory_order_relaxed),"ECSIM_BOUNDED_GATHER_WORKER_FAILED");
        for(std::size_t i=0;i<batch.size();++i) accumulate(terms[i]);
        batch.clear();
      };
      for(std::size_t i=0;i<owned.size();++i) {
        const auto& cell=owned[i];
        auto slot=sampleOffset[i];
        for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p)) {
          Check(slot<sampleOffset[i+1],"ECSIM_BOUNDED_GATHER_PARTICLE_LIST_CHANGED");
          batch.push_back({i,slot++,p});
          if(batch.size()==batchSize) flush();
        }
        Check(slot==sampleOffset[i+1],"ECSIM_BOUNDED_GATHER_PARTICLE_LIST_CHANGED");
      }
      if(!batch.empty()) flush();
    } else {
      for(const auto& cell:owned)
        for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p))
          accumulate(GatherMoverFields(cell,p,samples[sampleById.at(p)]));
    }
    gatherShapes+=samples.size();
    if(comoving) MPI_Allreduce(MPI_IN_PLACE,currentAudit.data(),Count,MPI_LONG_DOUBLE,MPI_SUM,
                              MPI_GLOBAL_COMMUNICATOR);
  }

  // Read-only, opt-in check on the particle response and the assembled
  // native rows. The production default does no copies or extra solves.
#include "particle_population/population_response_driver.h"

  // Identity right preconditioner: the composite-nodal path and
  // native_preconditioner = none. It is never applied (preconditioned=false).
  struct IdentityPreconditioner {
    void operator()(const Values& in,Values& out) const {out=in;}
  };

  // GMRES on the electric system with restarts on the true residual. With
  // preconditioned=true (native-constrained-amr only, owned rows), each
  // cycle solves A P^(-1) u = r and the estimate advances by P^(-1) u; the
  // stop test below still uses the true residual of A x = b. precondition
  // overwrites out with P^(-1) in on the owned rows without communication.
  template<class Action,class Residual,class Precondition=IdentityPreconditioner>
  K::KrylovResult SolveElectric(const Action& apply,const Residual& residual,
                                Values x,int length,int budget,int maxCalls,
                                double scale,bool owned,
                                const Precondition& precondition=Precondition{},
                                bool preconditioned=false) {
    using namespace AMPS::GMRES;
    Check(!preconditioned || owned,"ECSIM_BOUNDED_GMRES_PRECONDITIONER_REQUIRES_OWNED_ROWS");
    const auto start=std::chrono::steady_clock::now();
    const bool share=gmres.implementation==Implementation::Share;
    const auto comm=MPI_GLOBAL_COMMUNICATOR;
    const auto reduce=[&](double* coefficients,int n) {
      if(owned) MPI_Allreduce(MPI_IN_PLACE,coefficients,n,MPI_DOUBLE,MPI_SUM,comm);
    };
    const auto norm=[&](const Values& v) {
      BoundedOpenMP::Timer timer(BoundedOpenMP::Phase::Dot);
      double square=C::Dot(v,v);
      reduce(&square,1);
      return std::sqrt(square);
    };
    const auto identity=[](const Values& in,Values& out) {out=in;};

    // A replicated composite action must execute on the same trial
    // vector on all ranks. SHARE owns a disjoint interval on each rank
    // for its dot products. Only its action gathers the full vector.
    std::vector<int> counts,offsets;
    Values full;
    int first=0,local=0;
    if(share) {
      Check(x.size()<=INT_MAX,"ECSIM_GMRES_SHARE_VECTOR_TOO_LARGE");
      local=static_cast<int>(x.size());
      if(!owned) {
        counts.resize(PIC::nTotalThreads);
        offsets.resize(counts.size());
        const auto n=static_cast<long long>(x.size());
        for(int rank=0;rank<PIC::nTotalThreads;++rank) {
          offsets[rank]=n*rank/PIC::nTotalThreads;
          counts[rank]=n*(rank+1)/PIC::nTotalThreads-offsets[rank];
        }
        first=offsets[PIC::ThisThread];
        local=counts[PIC::ThisThread];
        full.resize(x.size());
      }
      int minimum=local;
      MPI_Allreduce(MPI_IN_PLACE,&minimum,1,MPI_INT,MPI_MIN,comm);
      Check(minimum>0,"ECSIM_GMRES_SHARE_EMPTY_PARTITION");
    }
    const auto shareApply=[&](const Values& in,Values& out) {
      if(owned) out=apply(in);
      else {
        MPI_Allgatherv(in.data(),local,MPI_DOUBLE,full.data(),counts.data(),offsets.data(),MPI_DOUBLE,comm);
        const auto result=apply(full);
        std::copy_n(result.begin()+first,local,out.begin());
      }
    };
    const auto ampsApply=[&](const Values& in,Values& out) {out=apply(in);};
    // Wall time of P^(-1) applications on this rank, seconds; reported in
    // the receipt as pc_apply_seconds and included in its seconds field.
    double pcApplySeconds=0.;
    const auto applyPreconditioner=[&](const Values& in,Values& out) {
      const auto begin=std::chrono::steady_clock::now();
      precondition(in,out);
      pcApplySeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    };
    Values pcScratch;
    // SHARE has no preconditioner argument. For a fixed right preconditioner
    // it receives the action A P^(-1) (share_cycle.h).
    const auto sharePreconditionedApply=[&](const Values& in,Values& out) {
      applyPreconditioner(in,pcScratch);
      shareApply(pcScratch,out);
    };
    const double target=.9*certificate*(scale==0. ? 1. : scale);
    int columns=0,calls=0,actions=0,workers=1;
    long long reductions=0,coefficients=0;
    double initial=0.;
    while(true) {
      auto r=residual(x);
      ++actions;
      const double beta=norm(r);
      if(calls==0) initial=beta;
      const bool converged=beta<=target;
      if(converged || !std::isfinite(beta) || columns>=budget || calls>=maxCalls) {
        if(!PIC::ThisThread && (gmres.explicitImplementation || gmres.diagnostics || !converged)) {
          const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
          std::fprintf(stderr,"ECSIM_GMRES_V1 method=%s backend=%s source=%s orthogonalization=%s dot=%s "
              "initial_guess=%s initial=%.17g scale=%.17g residual=%.17g target=%.17g "
              "columns=%d restarts=%d actions=%d reductions=%lld coefficients=%lld "
              "gathers=%d seconds=%.9f workers=%d preconditioner=%s pc_setup_seconds=%.9f "
              "pc_apply_seconds=%.9f pc_inverse_defect=%.3g status=%s\n",
              owned ? "native-constrained-amr" : "composite-nodal",Name(gmres.implementation),
              gmres.explicitImplementation ? "input" : "default",
              share ? "share_mgs" : Name(gmres.arithmetic.orthogonalization),
              share ? "share" : Name(gmres.arithmetic.dot),
              owned ? SolverConfig::Name(gmres.initialGuess) : "previous_field",
              initial,scale,beta,target,columns,std::max(0,calls-1),actions+columns,
              reductions,coefficients,share && !owned ? columns+calls : 0,seconds,workers,
              preconditioned ? SolverConfig::Name(gmres.nativePreconditioner) : "none",
              preconditioned ? pcSetupSeconds : 0.,pcApplySeconds,
              preconditioned ? pcInverseDefect : 0.,
              converged ? "converged" : "unconverged");
        }
        Check(converged,"ECSIM_BOUNDED_GMRES_TRUE_RESIDUAL");
        return {std::move(x),scale==0. ? beta : beta/scale,columns,std::max(0,calls-1)};
      }
      const int cycle=std::min(length,budget-columns);
      if(share) {
        Values rhs(r.begin()+first,r.begin()+first+local),correction(local);
        const double inner=std::max(std::numeric_limits<double>::epsilon(),.5*target/beta);
        columns+=preconditioned ? ShareCycle(sharePreconditionedApply,rhs,correction,cycle,inner,comm)
                                : ShareCycle(shareApply,rhs,correction,cycle,inner,comm);
        if(owned && preconditioned) {
          // Right preconditioning: the physical correction is P^(-1) u.
          applyPreconditioner(correction,pcScratch);
          for(std::size_t i=0;i<x.size();++i) x[i]+=pcScratch[i];
        } else if(owned) for(std::size_t i=0;i<x.size();++i) x[i]+=correction[i];
        else {
          MPI_Allgatherv(correction.data(),local,MPI_DOUBLE,full.data(),counts.data(),offsets.data(),MPI_DOUBLE,comm);
          for(std::size_t i=0;i<x.size();++i) x[i]+=full[i];
        }
      } else {
        if(calls==0) {
          int available=1;
          try {gmresWorkspace.Prepare(x.size(),cycle,!preconditioned);}
          catch(const std::exception&) {available=0;}
          MPI_Allreduce(MPI_IN_PLACE,&available,1,MPI_INT,MPI_MIN,comm);
          Check(available,"ECSIM_AMPS_GMRES_ALLOCATION_FAILED");
        }
        // The AMPS cycle applies P^(-1) itself and advances x by the
        // preconditioned directions (gmres.h, Workspace::directions).
        const auto result=preconditioned
            ? SolveCycle(r,x,cycle,.5*target,gmres.arithmetic,false,
                         gmresWorkspace,ampsApply,applyPreconditioner,reduce,beta)
            : SolveCycle(r,x,cycle,.5*target,gmres.arithmetic,true,
                         gmresWorkspace,ampsApply,identity,reduce,beta);
        if(result.columns>0) workers=columns==0 ? result.workers : std::min(workers,result.workers);
        columns+=result.columns;
        reductions+=result.reductions;
        coefficients+=result.coefficients;
        Check(result.stop!=Stop::NonFinite,"ECSIM_AMPS_GMRES_NONFINITE");
      }
      ++calls;
    }
  }

  void Publish(const Values& oldE,const Values& oldB) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Publish);
    // Publish both E times through P, including the high physical wall.
    // The native policy writes the next B into the spare slot and changes
    // the slot identities once. The reference keeps its copy convention.
    const auto oldOffset=CurrentBOffset/sizeof(double);
    const auto newOffset=PrevBOffset/sizeof(double);
    for(const auto& cell:owned) {
      const auto [i,j,k]=cell.index;
      auto* center=Centre(cell.block,i,j,k);
      const auto currentB=CurrentBOffset/sizeof(double), previousB=PrevBOffset/sizeof(double);
      for(int d=0;d<3;++d) {
        if(rows) center[previousB+d]=b[3*cell.leaf+d]+settings.magnetic[d];
        else {
          center[previousB+d]=center[currentB+d];
          center[currentB+d]=b[3*cell.leaf+d]+settings.magnetic[d];
        }
      }
      const auto& corners=mesh.CornerTrace(cell.leaf);
      for(unsigned c=0;c<8;++c) {
        auto* corner=Corner(cell.block,i+(c&1),j+(c>>1&1),k+(c>>2&1));
        const auto end=N::Operator::Gather(corners[c],e),halfField=N::Operator::Gather(corners[c],mid);
        for(int d=0;d<3;++d) {
          corner[CurrentEOffset/sizeof(double)+d]=settings.electric[d]+end[d];
          corner[OffsetE_HalfTimeStep/sizeof(double)+d]=settings.electric[d]+halfField[d];
        }
      }
    }
    if(rows) std::swap(CurrentBOffset,PrevBOffset);

    if(!compareReference) return;
    // Check the *stored* endpoints, including the outermost leaf and
    // corners on its high faces. In the reference check reconstruct the
    // addition of the constant lift and the midpoint formula in long
    // double from the input state. The tolerance bounds the additions,
    // curl products and scatter/gather terms in binary64.
    const auto verify=[](double stored,long double expected,long double scale) {
      const long double roundoff=128.*std::numeric_limits<double>::epsilon()*scale;
      Check(std::abs(static_cast<long double>(stored)-expected)<=roundoff,
            "ECSIM_NATIVE_AMR_STORED_UPDATE");
    };
    for(const auto& cell:owned) {
      const auto [i,j,k]=cell.index;
      const auto* center=Centre(cell.block,i,j,k);
      for(int d=0;d<3;++d) {
        const auto index=3*cell.leaf+d;
        long double expected=static_cast<long double>(oldB[index])+settings.magnetic[d];
        long double scale=std::abs(oldB[index])+std::abs(settings.magnetic[d]);
        verify(center[oldOffset+d],expected,scale);
        for(const auto& [k,coef]:mesh.CurlRows(cell.leaf)[d]) {
          const long double term=static_cast<long double>(dt)*coef*mid[k];
          expected-=term;
          scale+=std::abs(term);
        }
        verify(center[newOffset+d],expected,scale);
      }
      const auto& corners=mesh.CornerTrace(cell.leaf);
      for(unsigned c=0;c<8;++c) {
        const auto* corner=Corner(cell.block,i+(c&1),j+(c>>1&1),k+(c>>2&1));
        for(int d=0;d<3;++d) {
          long double end=settings.electric[d],halfField=end,scale=std::abs(end);
          for(const auto& [node,w]:corners[c]) {
            const auto index=3*node+d;
            const long double middle=static_cast<long double>(w)*mid[index];
            const long double previous=static_cast<long double>(w)*oldE[index];
            end+=2.*middle-previous;
            halfField+=middle;
            scale+=2.*std::abs(middle)+std::abs(previous);
          }
          verify(corner[CurrentEOffset/sizeof(double)+d],end,scale);
          verify(corner[OffsetE_HalfTimeStep/sizeof(double)+d],halfField,scale);
        }
      }
    }
  }

public:
  Advance(const Settings& config,Geometry geometry,bool native=false,bool shadow=false)
      :settings(config),origin(geometry.origin),leaves(std::move(geometry.leaves)),
       mesh(leaves,geometry.tick,geometry.coarseWidth,geometry.FieldKeys()),
       magneticGather(settings.magneticGather,mesh,leaves,geometry.wallTick),e(mesh.volume.size()),
       b(3*leaves.size()),mid(e.size()),compareReference(shadow),wallTick(geometry.wallTick),tick(geometry.tick),
       periodic(geometry.periodic) {
    if(!ThisThread && !periodic)
      std::printf("ECSIM_BOUNDED_MAGNETIC_V1 prescribed_mask=%u wall_nodes=%zu reconstruction=%s interface_samples=%zu\n",
          settings.magneticGather.prescribedFaces,magneticGather.PinnedCount(),
          settings.magneticGather.reconstruction==BoundedMagnetic::Reconstruction::LevelLocal ?
              "level-local" : "constrained",magneticGather.InterfaceCount());
    // A separate receipt, printed only when ghost faces are selected, so
    // the receipt above keeps its form. electric_wall names the Maxwell
    // closure: a background ghost layer is a solution of Faraday's law
    // only where the wall electric field is fixed.
    if(!ThisThread && !periodic && settings.magneticGather.ghostFaces)
      std::printf("ECSIM_BOUNDED_MAGNETIC_GHOST_V1 ghost_mask=%u ghost_nodes=%zu electric_wall=%s\n",
          settings.magneticGather.ghostFaces,magneticGather.GhostCount(),
          !settings.openFields ? "fixed" : settings.openFaces==63u ? "characteristic" : "mixed");
    {
      BoundedOpenMP::Timer storage(BoundedOpenMP::Phase::StorageSetup);
      if(BoundedOpenMP::settings.compactShape)
        particleShapes=std::make_unique<BoundedFieldStorage::ParticleShapes>(mesh,leaves.size());
      if(BoundedOpenMP::settings.packedCurl)
        packedCurl=std::make_unique<BoundedFieldStorage::CurlRows>(mesh,leaves.size(),!native && threadOperator);
      // Configure() admits field_partition = distributed only for the native
      // solve with packed serial curl storage.
      if(BoundedOpenMP::settings.distributedField)
        fieldPartition=std::make_unique<BoundedFieldStorage::FieldPartition>(mesh,*packedCurl,leaves.size(),
                                                                             MPI_GLOBAL_COMMUNICATOR);
    }
    std::map<Index,std::size_t> id;
    for(std::size_t l=0;l<leaves.size();++l) id.emplace(leaves[l].lower,l);
    Values coverage(leaves.size());
    Values ownerPlusOne(native ? leaves.size() : 0);
    EachCell([&](Block* block,int i,int j,int k,const Index&) {
      if(periodic && !geometry.Physical(block)) return;
      const double size=(block->xmax[0]-block->xmin[0])/cells[0];
      const auto p=geometry.Key(block,{i,j,k},size);
      const auto leaf=id.at(p);
      Check(leaves[leaf].width*tick==size,"nodal wind: distinct owner and catalogue leaf widths");
      const int bin=i+cells[0]*(j+cells[1]*k);
      const double* magnetic=Centre(block,i,j,k);
      for(int offset:{CurrentBOffset,PrevBOffset})
        CheckInitialField(magnetic+offset/sizeof(double),settings.magnetic);
      for(unsigned c=0;c<8;++c) {
        const double* electric=Corner(block,i+(c&1),j+(c>>1&1),k+(c>>2&1));
        for(int offset:{CurrentEOffset,OffsetE_HalfTimeStep})
          CheckInitialField(electric+offset/sizeof(double),settings.electric);
      }
      owned.push_back({block,{i,j,k},bin,leaf,{}});
      coverage[leaf]++;
      if(native) ownerPlusOne[leaf]=ThisThread+1;
    });
    // The symbolic routes below are fixed by the AMR trace and owner
    // layout. CheckLayout refuses a topology change before using them.
    sampleOffset.resize(owned.size()+1);
    if(threadGather)
      gatherScratch.assign(fieldThreads,std::vector<double>(particleShapes ? particleShapes->ScratchSize() : 0));
    if(threadDeposit || (!native && threadOperator)) {
      stagedCorners.resize(owned.size());
      cornerScatter.Build(mesh.nodes.size(),[&](const auto& emit) {
        for(std::size_t i=0;i<owned.size();++i) {
          const auto& trace=mesh.CornerTrace(owned[i].leaf);
          for(unsigned c=0;c<8;++c)
            for(const auto& [node,weight]:trace[c]) emit(node,{i,c,weight});
        }
      });
    }
    if(threadDeposit || threadGather || threadOperator || threadAssembly)
      std::printf("ECSIM_BOUNDED_FIELD_PLAN rank=%d corner_bytes=%zu packed_curl_bytes=%zu gather_scratch_bytes=%zu\n",
          ThisThread,cornerScatter.Bytes()+stagedCorners.capacity()*sizeof(CornerVectors),
          packedCurl ? packedCurl->Bytes() : 0,
          gatherScratch.empty() ? 0 : gatherScratch.size()*gatherScratch.front().capacity()*sizeof(double));
    Sum(coverage);
    Check(std::all_of(coverage.begin(),coverage.end(),[](double n){return n==1.;}),
          "nodal wind: mesh ownership is incomplete or duplicated");
    if(settings.current==Current::Comoving)
      comoving=std::make_unique<BoundedComoving>(mesh,leaves,wallTick,
                                                geometry.coarseWidth==2,settings.exteriorDrift,
                                                settings.periodicAxes);
    // field_partition = distributed also filters the comoving drift by rank
    // boxes (composite_nodal_drift.h). Only the mixed 2:1 chart has the box
    // filter; a uniform chart keeps the replicated filter.
    if(comoving && BoundedOpenMP::settings.distributedField) {
      const bool boxes=comoving->EnablePartition(MPI_GLOBAL_COMMUNICATOR);
      long long largest[3]{};
      if(boxes) {
        const auto& part=*comoving->mixedVelocity->partition;
        largest[0]=static_cast<long long>(part.chart[0].halo.Size());
        largest[1]=static_cast<long long>(part.chart[1].halo.Size());
        largest[2]=static_cast<long long>(part.masters.size());
      }
      MPI_Allreduce(MPI_IN_PLACE,largest,3,MPI_LONG_LONG,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
      if(!ThisThread) {
        if(boxes) {
          const auto& part=*comoving->mixedVelocity->partition;
          std::printf("ECSIM_BOUNDED_DRIFT_PARTITION_V1 chart=mixed filter=distributed dims=%dx%dx%d "
                      "halo=%d coarse_side=%d fine_side=%d coarse_halo_nodes_max=%lld "
                      "fine_halo_nodes_max=%lld raw_masters_max=%lld\n",
                      part.dims[0],part.dims[1],part.dims[2],MixedVelocity::Halo(),
                      comoving->mixedVelocity->coarse.side,comoving->mixedVelocity->fine.side,
                      largest[0],largest[1],largest[2]);
        } else std::printf("ECSIM_BOUNDED_DRIFT_PARTITION_V1 chart=uniform filter=replicated\n");
      }
    }
    if(settings.openFields) {
      radiation=std::make_unique<BoundedRadiation::Plan>(mesh,leaves,wallTick,tick,settings.openFaces);
      const double area=std::pow(tick*wallTick,2);
      // A selected face is covered exactly once; a face outside the
      // selection carries no impedance term at all.
      for(int face=0;face<6;++face)
        Check(((settings.openFaces>>face)&1u) ? std::abs(radiation->FaceArea(face)-area)<=1.e-11*area :
                                                radiation->FaceArea(face)==0.,
              "ECSIM_BOUNDED_RADIATION_FACE_COVERAGE");
      if(!ThisThread)
        std::printf("ECSIM_BOUNDED_RADIATION_V1 vacuum-impedance incoming_perturbation=zero\n");
    }
    // Faces whose wall rows stay in the solve. Without the radiation
    // closure there is none; with it, the selected faces (all six by
    // default, which keeps every wall row as before).
    const unsigned openMask=radiation ? settings.openFaces : 0u;
    // Wall-treatment library: the faces of a periodic axis are no walls. Their
    // masters (identified across the seam by the field keys) stay free.
    unsigned periodicFaceMask=0u;
    for(int d=0;d<3;++d) if(settings.periodicAxes&(1u<<d)) periodicFaceMask|=3u<<(2*d);
    std::size_t fixedWallNodes=0;
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
      // Freeze all three electric components, matching the intended
      // fixed background outer E of the stock uniform companion. A node
      // is frozen if it lies on at least one outer face that is not
      // open, so an edge between an open and a fixed face is fixed.
      const auto& at=mesh.nodes[n];
      unsigned onFaces=0;
      for(int d=0;d<3;++d) {
        if(at[d]==0) onFaces|=1u<<(2*d);
        if(at[d]==wallTick) onFaces|=2u<<(2*d);
      }
      if(!periodic && (onFaces&~openMask&~periodicFaceMask)) {
        ++fixedWallNodes;
        continue;
      }
      for(int d=0;d<3;++d) {
        free.push_back(3*n+d);
        rootVolume.push_back(std::sqrt(mesh.volume[3*n+d]));
      }
    }
    // A separate receipt, printed only for a face subset, so the
    // receipt above keeps its form for the six-face closure.
    if(!ThisThread && radiation && settings.openFaces!=63u)
      std::printf("ECSIM_BOUNDED_RADIATION_FACES_V1 open_mask=%u fixed_wall_nodes=%zu\n",
          settings.openFaces,fixedWallNodes);
    if(!ThisThread && settings.periodicAxes)
      std::printf("ECSIM_WALL_PERIODIC_V1 axes=%u fixed_wall_nodes=%zu electric_masters=%zu\n",
          settings.periodicAxes,fixedWallNodes,mesh.nodes.size());
    if(settings.relaxFaces) BuildRelaxation(geometry.coarseWidth);
    if(native) {
      Sum(ownerPlusOne);
      std::vector<int> owners;
      for(double rank:ownerPlusOne) owners.push_back(int(rank)-1);
      if(BoundedOpenMP::settings.orderedSums) {
        // Configure() admits field_sums = ordered only with field_partition = distributed.
        try {orderedSum=std::make_unique<BoundedFieldStorage::OrderedSum>(mesh,owners,MPI_GLOBAL_COMMUNICATOR);}
        catch(const std::exception& error) {Check(false,error.what());}
        if(comoving) comoving->orderedSum=orderedSum.get();
      }
      std::vector<std::size_t> localLeaves;
      for(const auto& cell:owned) localLeaves.push_back(cell.leaf);
      std::vector<bool> freeMaster(mesh.nodes.size());
      for(auto dof:free) freeMaster[dof/3]=true;
      rows=std::make_unique<NativeAMR::ElectricRows>(mesh,owners,freeMaster,localLeaves,half,
          threadOperator ? fieldThreads : 1,threadAssembly ? fieldThreads : 1,
          radiation ? &radiation->Diagonal() : nullptr);
      if(threadOperator || threadAssembly)
        std::printf("ECSIM_FIELD_PLAN rank=%d native_bytes=%zu\n",ThisThread,rows->ThreadPlanBytes());
      long long storage[]{static_cast<long long>(rows->Rows()),static_cast<long long>(rows->Blocks())};
      MPI_Allreduce(MPI_IN_PLACE,storage,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      Check(storage[0]==static_cast<long long>(free.size()),"ECSIM_NATIVE_AMR_LOST_ROWS");
      if(BoundedOpenMP::settings.ownerSums) {
        // field_sums = owner (stage 3, step 3.1). The parser admits it only
        // with field_partition = distributed, and Configure() requires the
        // packed serial curl, so packedCurl and orderedSum exist here.
        {
          BoundedOpenMP::Timer setup(BoundedOpenMP::Phase::OwnedSetup);
          try {
            ownedLayout=std::make_unique<OwnedField::Layout>(mesh,owners,rows->MasterOwners(),free,*packedCurl,
                magneticGather,comoving && comoving->Partitioned() ? comoving->mixedVelocity.get() : nullptr,
                MPI_GLOBAL_COMMUNICATOR);
            ownedLayout->SignedZeroTest(*rows,*orderedSum);
          } catch(const std::exception& error) {Check(false,error.what());}
          OwnerSumSelfTest();
          ownedLayout->Receipt();
        }
        if(BoundedOpenMP::settings.diagnostics==BoundedOpenMP::Diagnostics::Trace) ownedLayout->Benchmark();
        if(BoundedOpenMP::settings.ownedField) {
          // field_partition = owned needs the comoving current with the
          // partitioned mixed 2:1 drift chart: native_source current =
          // bounded-relative and lunar_wind refined_width_km > 0.
          Check(comoving && comoving->Partitioned() && ownedLayout->mixed==comoving->mixedVelocity.get(),
                "ECSIM_BOUNDED_OWNED_REQUIRES_PARTITIONED_MIXED_DRIFT");
          ownedDrift=true;
          {
            // The owned operators' term lists (step 3.3) and the persistent
            // vectors of the owned step (step 3.4).
            BoundedOpenMP::Timer setup(BoundedOpenMP::Phase::OwnedSetup);
            ownedLayout->BuildOperators(mesh,*packedCurl,magneticGather);
            AllocateOwned();
          }
          if(!ThisThread)
            std::printf("ECSIM_BOUNDED_OWNED_STEP_V1 step=3.4 drift=owned nodal_b=owned deposit_sum=owned "
                        "field=owned operators=owned witness=%s\n",StorageWitness() ? "stage2_bitwise" : "off");
        }
      }
      if(!ThisThread)
        std::printf("ECSIM_NATIVE_CONSTRAINED_AMR_V1 leaves=%zu masters=%zu rows=%lld blocks=%lld current=%s shadow=%d theta=%.17g dt=%.17g max_iter_per_call=%d max_restarts=%d preconditioner=%s initial_guess=%s\n",
                    leaves.size(),mesh.nodes.size(),storage[0],storage[1],
                    comoving ? "bounded-relative" : "laboratory",int(compareReference),
                    theta,dt,nativeKrylovLength,nativeKrylovRestarts,
                    SolverConfig::Name(gmres.nativePreconditioner),SolverConfig::Name(gmres.initialGuess));
      return;
    }
    if(!ThisThread)
      std::printf("ECSIM_COMPOSITE_NODAL_V1 leaves=%zu masters=%zu unknowns=%zu width_ratio=%d current=%s\n",
                  leaves.size(),mesh.nodes.size(),free.size(),geometry.coarseWidth,
                  settings.current==Current::Comoving ? "comoving" : "laboratory");
  }

  void CheckLayout() const {
    // Refuse a changed topology or owner list on every rank before any
    // deposition or reduction. The cached volume and trace belong to
    // this hierarchy and cannot be used to remap old fields.
    int changed=tree!=Mesh::mesh || generation!=Mesh::mesh->nMeshModificationCounter ||
                dt!=dtTotal;
    if(!changed) for(const auto& cell:owned)
      if(cell.block->Thread!=ThisThread || !cell.block->block) changed=1;
    MPI_Allreduce(MPI_IN_PLACE,&changed,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Check(!changed,"ECSIM_COMPOSITE_NODAL_FIXED_LAYOUT_CHANGED");
  }

  void Prepare() {
#ifdef AMPS_B1_PRESCRIBED_PULSE
    if(loaded) {
      CheckLayout();
      return;
    }
    if(pulse) {
      CheckPulseLayout();
      return;
    }
#endif
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Prepare);
    CheckLayout();
    Check(!prepared,"ECSIM_NATIVE_AMR_DOUBLE_DEPOSIT");
    Measure(BoundedOpenMP::Phase::SourceClear,[&]{
      if(!ownedDrift) return preparedSource.assign(e.size(),0.);
      // field_partition = owned: j0 is re-zeroed on T only (the deposit
      // writes T only). Witness runs zero the whole vector, so that
      // CoversSupport can check the deposit's support before the fold.
      if(StorageWitness()) std::fill(preparedSource.begin(),preparedSource.end(),0.);
      else for(auto i:ownedLayout->touched) std::fill_n(preparedSource.data()+3*i,3,0.);
    });
    Deposit(preparedSource);
    if(AMRPolicies::WindExperimentEnabled()) {
      // The native solve must use precisely the CSR assembled from the
      // lists just deposited above. Assemble it here in the instrumented
      // experiment so the final Task 8 look-ahead is also checked against
      // the committed lists, even though that cache never enters GMRES.
      if(rows) Measure(BoundedOpenMP::Phase::Assembly,[&]{rows->Assemble(owned,fourPi*half);});
      AuditResponse(preparedSource,true);
    }
    prepared=true;
  }

#ifdef AMPS_B1_PRESCRIBED_PULSE
  void CheckPulseLayout() const {
    CheckLayout();
    int occupied=0;
    for(const auto& cell:owned)
      occupied|=cell.block->block->FirstCellParticleTable[cell.bin]!=-1;
    MPI_Allreduce(MPI_IN_PLACE,&occupied,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Check(!occupied,"ECSIM_B1_PRESCRIBED_PULSE_REQUIRES_VACUUM");
  }

  void InstallPulse(const PulseSpecification& spec) {
    CheckPulseLayout();
    Check(!pulse && tick*wallTick==32. && (dt==.125 || dt==.0625) &&
          (spec.sign==1. || spec.sign==-1.) && settings.current==Current::Laboratory &&
          !settings.fieldThroughAbsorbingSphere && !comoving &&
          settings.magnetic==Vec{} && !setParticle_BC,
          "ECSIM_B1_PRESCRIBED_PULSE_REQUIRES_COMPACT_STATIC_CHART");
    std::vector<std::size_t> localLeaves;
    for(const auto& cell:owned) localLeaves.push_back(cell.leaf);
    pulse=std::make_unique<B1Pulse::Advance>(mesh,leaves,std::move(localLeaves),tick,
        wallTick,origin,settings.electric,dt,bool(rows),spec);
  }

  void InstallLoaded(const LoadedSpecification& spec) {
    const bool compact=!periodic && spec.coarseCount==8 && tick*wallTick==32. && (dt==.125 || dt==.0625);
    const bool wind=!periodic && spec.coarseCount>=16 && tick*wallTick==4. && spec.particleIdOffset>=0;
    const bool torus=periodic && spec.coarseCount==4 && (wallTick==4 || wallTick==8) &&
                     tick==1. && dt==.125 && spec.particleIdOffset>=0 && spec.initialElectric;
    Check(!pulse && !loaded && (compact || wind || torus) &&
          !settings.fieldThroughAbsorbingSphere && !BoundedOpenMP::Hybrid() &&
          (!setParticle_BC || spec.particleIdOffset>=0),
          "ECSIM_B1_LOADED_REQUIRES_BODY_FREE_FIXED_CHART");
    const std::string_view source=spec.source;
    Check(source=="laboratory" || (comoving && (source=="relative" || source=="split")),
          "ECSIM_B1_LOADED_SOURCE_MISMATCH");
    splitSource=source=="split";
    loadedIdOffset=spec.particleIdOffset;
    std::vector<std::size_t> localLeaves;
    for(const auto& cell:owned) localLeaves.push_back(cell.leaf);
    loaded=std::make_unique<B1Pulse::Advance>(mesh,leaves,std::move(localLeaves),tick,
        wallTick,origin,settings.electric,settings.magnetic,dt,bool(rows),spec,periodic);
  }

  void StepLoaded() {
    CheckLayout();
    // The drift passes and old-B volume projection are shared with the
    // stock bounded mover. The current feeds the enriched test functions
    // while the physical force uses the unshifted velocity.
    auto nodalB=mesh.MagneticNodes(loaded->CenteredMagnetic());
    for(std::size_t i=0;i<nodalB.size();++i) nodalB[i]+=settings.magnetic[i%3];
    if(comoving) PrepareDrift(nodalB);
    std::vector<B1Pulse::Marker> markers;
    for(const auto& cell:owned)
      for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p)) {
        Vec x{},velocity{},field{},u{},motional{};
        PB::GetX(x.data(),p);
        PB::GetV(velocity.data(),p);
        const int species=PB::GetI(p);
        const auto units=Units::ParticleChargeMass(species);
        const auto weight=cell.block->block->GetLocalParticleWeight(species)*
                          PB::GetIndividualStatWeightCorrection(p);
        VisitShape(cell.leaf,LocalPosition(x),[&](std::size_t node,double w) {
          for(int d=0;d<3;++d) {
            field[d]+=w*nodalB[3*node+d];
            if(comoving) {
              u[d]+=w*comoving->velocity[3*node+d];
              motional[d]+=w*comoving->motional[3*node+d];
            }
          }
        });
        Vec t=field;
        const double a=half*units.qGaussian/units.mGaussian;
        for(int d=0;d<3;++d) {
          t[d]*=a;
          u[d]+=a*motional[d];
        }
        B1Pulse::Marker record{p,cell.leaf,units.qGaussian,units.mGaussian,
                              units.qGaussian*weight,x,velocity,field,P::Rotate(u,t)};
        if(loadedIdOffset>=0)
          std::memcpy(&record.id,PB::GetParticleDataPointer(p)+loadedIdOffset,sizeof(record.id));
        markers.push_back(record);
      }
    loaded->StepLoaded(std::move(markers),splitSource);
  }

  void ObserveLoaded(long slot,const double* velocity) {
    loaded->ObserveLoaded(slot,velocity);
  }

  void RecordArrival(bool delivered,std::uint64_t id,double q,const Vec& face,const Vec& endpoint,
                     const Vec& velocity,double age) {
    loaded->RecordArrival(delivered,id,q,face,endpoint,velocity,age);
  }

  void LoadedMean(const Vec& lower,Vec& electric,Vec& magnetic) const {
    Index key{};
    for(int d=0;d<3;++d) key[d]=std::lround((lower[d]-origin[d])/tick);
    const auto order=[](const Index& x) {return std::tie(x[2],x[1],x[0]);};
    const auto leaf=std::lower_bound(leaves.begin(),leaves.end(),key,[&](const auto& a,const Index& b) {
      return order(a.lower)<order(b);
    });
    Check(loaded && leaf!=leaves.end() && leaf->lower==key,"B1 invalid cell-mean request");
    loaded->CellMean(leaf-leaves.begin(),electric,magnetic);
  }

  void FinishLoaded() const {
    loaded->FinishLoaded();
    if(loadedIdOffset<0) return;
    std::vector<B1Pulse::ChargeSample> samples;
    for(const auto& cell:owned)
      for(long p=cell.block->block->FirstCellParticleTable[cell.bin];p!=-1;p=PB::GetNext(p)) {
        B1Pulse::ChargeSample q{};
        q.leaf=cell.leaf;
        const int species=PB::GetI(p);
        q.charge=Units::ParticleChargeMass(species).qGaussian*
                 cell.block->block->GetLocalParticleWeight(species)*
                 PB::GetIndividualStatWeightCorrection(p);
        PB::GetX(q.position.data(),p);
        std::memcpy(&q.id,PB::GetParticleDataPointer(p)+loadedIdOffset,sizeof(q.id));
        samples.push_back(q);
      }
    loaded->FinishCharge(samples);
  }
#endif

  // The native electric solve of both paths (the stage-2 statements,
  // unchanged): assemble, previous = D^(1/2) e on the owned free rows,
  // rhs = D^(-1/2) f - A previous, then GMRES for the increment. Returns
  // previous + increment, the midpoint on the owned free rows scaled by
  // D^(1/2). Reads e and f on the owned free rows only. Collective.
  Values SolveNative(const Values& f,double rhsScale) {
    if(!AMRPolicies::WindExperimentEnabled())
      Measure(BoundedOpenMP::Phase::Assembly,[&]{rows->Assemble(owned,fourPi*half);});
    // Solve for D^(1/2)(e_mid-e_old). A restart corrects the
    // accumulated increment. The midpoint RHS sets the residual scale.
    const auto previous=rows->Restrict(e,1);
    const auto rhs=Measure(BoundedOpenMP::Phase::NativeInitialAction,[&]{
      return C::Diff(rows->Restrict(f,-1),rows->Multiply(previous));
    });
    const int length=nativeKrylovLength;
    const int restarts=nativeKrylovRestarts;
    const int budget=length*(restarts+1);
    const auto nativeAction=[&](const Values& z) {
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Apply);
      return rows->Multiply(z);
    };
    // First estimate of the increment z = D^(1/2)(e_mid-e^n). previous_field
    // starts at z=0 (e_mid=e^n). zero_perturbation starts at z=-D^(1/2)e^n,
    // i.e. e_mid=0 on the free rows, whose first residual is D^(-1/2)f.
    Values start(rhs.size());
    if(gmres.initialGuess==SolverConfig::NativeInitialGuess::ZeroPerturbation)
      for(std::size_t i=0;i<start.size();++i) start[i]=-previous[i];
    // Optional block-Jacobi right preconditioner, refactored from this
    // step's assembled matrix before the Krylov solve (collective).
    const bool preconditioned=gmres.nativePreconditioner!=SolverConfig::NativePreconditioner::None;
    pcSetupSeconds=pcInverseDefect=0.;
    if(preconditioned) {
      const auto begin=std::chrono::steady_clock::now();
      pcInverseDefect=rows->FactorBlockJacobi(
          gmres.nativePreconditioner==SolverConfig::NativePreconditioner::BlockJacobiFull);
      pcSetupSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    }
    const auto blockJacobi=[&](const Values& in,Values& out) {rows->ApplyBlockJacobi(in,out);};
    auto result=[&] {
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Krylov);
      const auto residualOf=[&](const Values& z){return C::Diff(rhs,nativeAction(z));};
      return preconditioned
          ? SolveElectric(nativeAction,residualOf,std::move(start),length,budget,restarts+1,
                          rhsScale,true,blockJacobi,true)
          : SolveElectric(nativeAction,residualOf,std::move(start),length,budget,restarts+1,
                          rhsScale,true);
    }();
    solveColumns=result.iterations;
    solveRestarts=result.restarts;
    solveActions=rows->Actions();
    return V::Axpy(previous,1.,result.midpoint);
  }

  // ---- stage 3, step 3.4: the owned step (field_partition = owned) --------
  // Design section 7: the stage-2 step's arithmetic (Step below, rows
  // branch) on the owned sets, with the primitives between the kernels: P1
  // (MidHalo), P3 (CurlHalo), P2 (fold) and S (Combine; MPI_MAX for the
  // maxima). Every output is bitwise the stage-2 value (test W1), so the
  // run reproduces field_partition = distributed with field_sums = owner
  // (test B1). Timing (trace runs): each compute phase holds owned-set
  // loops only; the halos are timed under owned_exchange, the folds under
  // drift_sum, source_sum and response_sum, the scalar sums under
  // scalar_sum, and no timer encloses a primitive inside a compute phase
  // (test O1). Called after Prepare. Collective.
  void StepOwned() {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Advance);
    prepared=false;
    const auto& layout=*ownedLayout;
    // j0 on M; the update adds K mid in place, giving jmid on M.
    Values& current=preparedSource;
    // Design 7.4 and 7.5: f on M, f/sqrt(V) on F, the rhs scale (S).
    Measure(BoundedOpenMP::Phase::RightHandSide,[&]{
      OwnedRhs(e,b,current,store.f);
      OwnedScaled(store.f,store.scaled);
    });
    ++transposeCalls;
    long double rhsSquares=Measure(BoundedOpenMP::Phase::RightHandSide,[&]{
      return layout.FreeDot(store.scaled,store.scaled);
    });
    layout.Combine(&rhsSquares,1);
    const double rhsScale=std::sqrt(static_cast<double>(rhsSquares));
    if(StorageWitness()) WitnessRhs();
    // Design 7.6 and 7.7: the native solve (unchanged), then mid on T.
    const auto midpointRows=SolveNative(store.f,rhsScale);
    Measure(BoundedOpenMP::Phase::MidpointSum,[&]{OwnedMid(midpointRows,mid);});
    Measure(BoundedOpenMP::Phase::OwnedExchange,[&]{layout.MidHalo(mid);});
    if(StorageWitness()) WitnessMid(midpointRows);
    // Design 7.8 and 7.9: curl on L, P3 to H; K mid on T, P2 to M.
    Measure(BoundedOpenMP::Phase::Curl,[&]{layout.Curl(*packedCurl,mid,store.curl);});
    ++curlCalls;
    Measure(BoundedOpenMP::Phase::OwnedExchange,[&]{layout.CurlHalo(store.curl);});
    Measure(BoundedOpenMP::Phase::Response,[&]{OwnedResponse(mid,store.response);});
    Measure(BoundedOpenMP::Phase::ResponseSum,[&]{layout.fold.Apply(store.response.data(),3,layout.comm);});
    if(StorageWitness()) WitnessCurlResponse();
    // Design 7.10 and 7.11: applied, the residual (in place), the scaled
    // residual and its norm (S).
    Measure(BoundedOpenMP::Phase::Residual,[&]{OwnedApplied(mid,store.curl,store.response,store.applied);});
    ++transposeCalls;
    if(StorageWitness()) WitnessApplied();
    long double residualSquares=Measure(BoundedOpenMP::Phase::ResidualNorm,[&]{
      OwnedResidual(store.applied,store.f,store.applied,store.sr);
      return layout.FreeDot(store.sr,store.sr);
    });
    layout.Combine(&residualSquares,1);
    const double residualNorm=std::sqrt(static_cast<double>(residualSquares));
    relative=rhsScale>0 ? residualNorm/rhsScale : residualNorm;
    Check(std::isfinite(relative) && relative<=certificate,"nodal wind: scaled physical residual failed");
    if(StorageWitness()) WitnessResidual();
    // Design 7.12 and 7.13: en on T, bn on L and H, jmid on M, and the
    // owner partials of the work, residual work, energy change and face
    // works, combined in one S call (as in the stage-2 owner sums).
    long double totals[9]{};
    Measure(BoundedOpenMP::Phase::FieldUpdate,[&]{
      OwnedUpdate(mid,e,b,store.curl,store.response,store.en,store.bn,current);
      totals[0]=layout.MasterDot(mid,current);
      totals[1]=layout.MasterDot(mid,store.applied);
      totals[2]=layout.Energy(mesh,store.en,e,store.bn,b);
      if(radiation) {
        const auto faces=radiation->WorkPartial(mid,layout.masters);
        std::copy(faces.begin(),faces.end(),totals+3);
      }
    });
    layout.Combine(totals,9);
    const double work=dt*static_cast<double>(totals[0]);
    const double residualWork=2*static_cast<double>(totals[1])/fourPi;
    const long double dField=totals[2]/(2*fourPi);
    const double background=std::pow(tick*wallTick,3)*
        (P::Inner(settings.electric,settings.electric)+P::Inner(settings.magnetic,settings.magnetic))/(2*fourPi);
    const long double scale=std::max<long double>({background,std::abs(dField),
                                                  std::abs(work),1.e-300L});
    long double radiationWork=0.;
    if(radiation) {
      for(int face=0;face<6;++face) outgoingFieldWork[face]=totals[3+face]*(dt/fourPi);
      for(long double faceWork:outgoingFieldWork) radiationWork+=faceWork;
    }
    if(StorageWitness()) WitnessUpdate(rhsSquares,residualSquares,totals);
    fieldDefect=static_cast<double>(dField+work+radiationWork-residualWork)/scale;
    Check(std::isfinite(fieldDefect) && std::abs(fieldDefect)<=2e-11,
          "nodal wind: perturbation Maxwell work balance failed");
    e.swap(store.en);
    b.swap(store.bn);
    // max|E| over M and max|B| over L, then MPI_MAX (exact in any order).
    double maxima[2]{0.,0.};
    Measure(BoundedOpenMP::Phase::FieldUpdate,[&]{
      for(auto i:layout.masterDofs) maxima[0]=std::max(maxima[0],std::abs(e[i]));
      for(auto i:layout.leafDofs) maxima[1]=std::max(maxima[1],std::abs(b[i]));
    });
    {
      BoundedOpenMP::Timer sum(BoundedOpenMP::Phase::ScalarSum);
      MPI_Allreduce(MPI_IN_PLACE,maxima,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    }
    maxE=maxima[0];
    maxB=maxima[1];
    if(StorageWitness()) WitnessMaxima();
    SetMoverFields();
    if(comoving) {
      sourceError=static_cast<double>(currentAudit[PerturbationRelative]-work)/scale;
      Check(std::isfinite(sourceError) && std::abs(sourceError)<=2e-11,
            "relative current: mover samples disagree with the field-visible work");
    }
    AuditResponse(current);
    // en and bn now hold the old fields; Publish reads them only with
    // compare_reference, which field_partition = owned refuses.
    Publish(store.en,store.bn);
    if(StorageWitness() && !ThisThread)
      std::printf("ECSIM_BOUNDED_OWNED_SHADOW_V1 step=%llu shadow_checks=%llu owner_sums=bounded "
                  "drift=owned_bitwise operators=owned_bitwise field=owned ghosts=bitwise\n",
                  static_cast<unsigned long long>(report.step+1),layout.shadowChecks);
  }

  void Step() {
#ifdef AMPS_B1_PRESCRIBED_PULSE
    if(loaded) {
      try {StepLoaded();}
      catch(const std::exception& error) {Check(false,error.what());}
      return;
    }
    if(pulse) {
      CheckPulseLayout();
      try {pulse->Step();}
      catch(const std::exception& error) {Check(false,error.what());}
      return;
    }
#endif
    if(!prepared) Prepare();
    else CheckLayout();
    RequireCommittedResponseForSolve();
    if(ownedDrift) return StepOwned();
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Advance);
    auto j0=std::move(preparedSource);
    prepared=false;
    // Eliminate b_m=b^n-s L e_m from integrated Ampère, using s=dt/2
    // and c=1 in Gaussian NORM:
    // (D + s² L^T V_B L + 4πs K + s Γ) e_m =
    //     D e^n + s L^T V_B b^n - 4πs j0.
    // Fixed wall perturbations are zero at n, midpoint and n+1. Expand
    // inserts these zeros before applying the operator. Restrict excludes
    // the corresponding test rows. No constraint modifies an interior row.
    // The radiation closure instead retains all wall rows and adds the
    // positive surface impedance s Γ. The incoming perturbation is zero
    // and contributes no right-hand-side term.
    // For y = D^(1/2) e_m, minimize ||D^(-1/2)r||_2 on the free rows.
    // Faraday uses exactly the L in this Schur product. For free-row
    // r=A e_m-f the work defect predicted by the algebra is 2 e_m^T r/4π.
    const auto f=Measure(BoundedOpenMP::Phase::RightHandSide,[&]{
      return V::Axpy(V::Axpy(Mass(e),half,CurlTranspose(b)),-fourPi*half,j0);
    });
    const auto scaledRhs=Measure(BoundedOpenMP::Phase::RightHandSide,[&]{return Restrict(f,true);});
    // curlOfU, when given, must be Curl(u) of the same storage; the
    // partitioned advance passes the midpoint curl it also uses in Faraday.
    // responseOfU, when given, must be Response(u) on the same path; the
    // partitioned advance passes the midpoint response it also adds to j0.
    const auto apply=[&](const Values& u,bool original=false,bool allowThreads=true,
                         const Values* curlOfU=nullptr,const Values* responseOfU=nullptr) {
      const bool parallel=allowThreads && !original;
      Values computed,computedResponse;
      const Values& curlU=curlOfU ? *curlOfU : (computed=Curl(u,original,parallel));
      const Values& responseU=responseOfU ? *responseOfU : (computedResponse=Response(u,parallel));
      auto result=V::Axpy(V::Axpy(Mass(u),half*half,CurlTranspose(curlU,original,parallel)),
                     fourPi*half,responseU);
      if(radiation) {
        const auto& diag=radiation->Diagonal();
        for(std::size_t i=0;i<result.size();++i) result[i]+=(half*diag[i])*u[i];
      }
      return result;
    };
    const auto factoredAction=[&](const Values& y,bool original){
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Apply);
      return Restrict(apply(Expand(y),original),true);
    };
    // The scaled previous field starts the composite and reference solves.
    // The native solve starts from its own increment, so field_partition =
    // distributed skips it there (no other value depends on it).
    Values guess;
    if(!fieldPartition || !rows || compareReference)
      guess=Measure(BoundedOpenMP::Phase::RightHandSide,[&]{
        Values scaled=Restrict(e);
        for(std::size_t i=0;i<scaled.size();++i) scaled[i]*=rootVolume[i];
        return scaled;
      });
    // ||D^(-1/2) f|| on the free rows, formed once (the GMRES scale and the
    // residual certificate below use the same value).
    // field_sums = owner: the same norm as an owner-blocked sum (rounded to
    // double before the square root, as C::Dot is).
    long double rhsSquares=0.;
    const double rhsScale=Measure(BoundedOpenMP::Phase::RightHandSide,[&]{
      if(!ownedLayout) return K::Norm(scaledRhs);
      rhsSquares=ownedLayout->FreeDot(scaledRhs,scaledRhs);
      ownedLayout->Combine(&rhsSquares,1);
      return std::sqrt(static_cast<double>(rhsSquares));
    });
    const auto referenceSolve=[&](bool original) {
      const auto action=[&](const Values& y){return factoredAction(y,original);};
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Krylov);
      const auto dot=[](const Values& a,const Values& b) {
        BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Dot);
        return C::Dot(a,b);
      };
      return K::SolveWithDot(action,guess,60,250,250,.9*certificate,K::Norm(scaledRhs),
          [&](const Values& y){return C::Diff(scaledRhs,action(y));},[](Values r){return r;},dot);
    };
    const Values diagnosticOldStage=gmres.diagnostics ? mid : Values{};
    if(gmres.diagnostics) {
      // Evaluate starts with the independent factored operator on the
      // exact same pre-solve state. Do not publish or modify the guess.
      // I0 zeros total E on free rows, while I0p leaves the lift intact.
      Values cold(e.size());
      for(auto index:free) cold[index]=-settings.electric[index%3];
      const auto residualNorm=[&](const Values& field) {
        return K::Norm(Restrict(C::Diff(f,apply(field)),true));
      };
      const double current=residualNorm(e);
      const double zeroTotal=residualNorm(cold);
      const bool valid=!diagnosticPreviousE.empty();
      double extrapMid=current,extrapHistory=current,oldStage=current,defect=0.;
      if(valid) {
        Values fromMid=e,fromHistory=e;
        for(auto index:free) {
          fromMid[index]+=e[index]-mid[index];
          fromHistory[index]+=.5*(e[index]-diagnosticPreviousE[index]);
          defect=std::max(defect,std::abs(fromMid[index]-fromHistory[index]));
        }
        extrapMid=residualNorm(fromMid);
        extrapHistory=residualNorm(fromHistory);
        oldStage=residualNorm(mid);
      }
      if(!PIC::ThisThread)
        std::fprintf(stderr,"ECSIM_GMRES_SCREEN method=%s step=%llu valid=%d scale=%.17g "
            "previous=%.17g zero_total=%.17g zero_perturbation=%.17g "
            "extrapolated_midpoint=%.17g extrapolated_history=%.17g previous_stage=%.17g defect=%.17g\n",
            rows ? "native-constrained-amr" : "composite-nodal",
            static_cast<unsigned long long>(report.step+1),valid,K::Norm(scaledRhs),
            current,zeroTotal,K::Norm(scaledRhs),extrapMid,extrapHistory,oldStage,defect);
    }
    if(rows) {
      const auto midpointRows=SolveNative(f,rhsScale);
      // Each free master has one owner, so this sum assembles disjoint
      // parts. A gather of the owners' values (plus +0, which the sum adds)
      // gives the same bits but measured 0.009 s/step slower at 128 ranks
      // (stage2_20261222), so the Allreduce stays.
      mid=rows->ExpandOwned(midpointRows);
      Measure(BoundedOpenMP::Phase::MidpointSum,[&]{Sum(mid);});
      if(StorageWitness() && ownedLayout)
        ownedLayout->ShadowRoute(ownedLayout->midHalo,mid.data(),3,"ECSIM_OWNED_SHADOW_MID");
      if(compareReference) {
        // Excite all free rows even for a quiet or vacuum RHS. Use the
        // separate leaf-factor action and a scratch midpoint with no
        // field publication, source events or particle movement.
        Values probe(e.size());
        for(const auto i:free) probe[i]=std::sin(double(1+i));
        const auto factored=rows->Restrict(apply(probe,true),-1);
        const auto folded=rows->Multiply(rows->Restrict(probe,1));
        const auto error=C::Diff(factored,folded);
        double squared[2]{C::Dot(error,error),C::Dot(factored,factored)};
        MPI_Allreduce(MPI_IN_PLACE,squared,2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
        shadowMatrixError=std::sqrt(squared[0]/squared[1]);
        Check(shadowMatrixError<=1.e-12,"ECSIM_NATIVE_AMR_SHADOW_OPERATOR");
        const auto reference=referenceSolve(true);
        const auto other=Expand(reference.midpoint);
        const auto refError=Restrict(C::Diff(apply(other,true),f),true);
        const double scale=K::Norm(scaledRhs);
        shadowResidual=K::Norm(refError)/(scale>0. ? scale : 1.);
        Check(shadowResidual<=certificate,"ECSIM_NATIVE_AMR_SHADOW_RESIDUAL");
        long double difference=0.;
        for(std::size_t k=0;k<mid.size();++k) {
          const long double d=static_cast<long double>(mid[k])-other[k];
          difference+=d*d*mesh.volume[k];
        }
        shadowFieldNorm=std::sqrt(difference);
      }
    } else {
      const int length=gmres.maxIterPerCall>0 ? std::min(250,gmres.maxIterPerCall) : 60;
      const int calls=gmres.maxRestarts>=0 ? std::min(gmres.maxRestarts+1,250) : 250;
      const auto action=[&](const Values& y){return factoredAction(y,false);};
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::Krylov);
      auto solution=SolveElectric(action,[&](const Values& y){return C::Diff(scaledRhs,action(y));},
                                  std::move(guess),length,250,calls,K::Norm(scaledRhs),false);
      mid=Expand(solution.midpoint);
      solveColumns=solution.iterations;
      solveRestarts=solution.restarts;
    }
    // field_partition = distributed forms L e_m once for the residual check
    // and for Faraday below (the same packed rows, so the same bits).
    // It also forms K e_m once for the residual and for j_mid below.
    Values curlMid,responseMid;
    if(fieldPartition) curlMid=Curl(mid,false,false);
    if(StorageWitness() && ownedLayout)
      ownedLayout->ShadowRoute(ownedLayout->curlHalo,curlMid.data(),3,"ECSIM_OWNED_SHADOW_CURL");
    const auto applied=Measure(BoundedOpenMP::Phase::Residual,[&]{
      if(fieldPartition) responseMid=Response(mid,false);
      return apply(mid,false,false,fieldPartition ? &curlMid : nullptr,
                   fieldPartition ? &responseMid : nullptr);
    });
    std::optional<BoundedOpenMP::Timer> norms(std::in_place,BoundedOpenMP::Phase::ResidualNorm);
    const auto residual=C::Diff(applied,f),sr=Restrict(residual,true);
    const double rhsNorm=rhsScale;
    long double residualSquares=0.;
    double residualNorm;
    if(ownedLayout) {
      residualSquares=ownedLayout->FreeDot(sr,sr);
      ownedLayout->Combine(&residualSquares,1);
      residualNorm=std::sqrt(static_cast<double>(residualSquares));
    } else residualNorm=K::Norm(sr);
    relative=rhsNorm>0 ? residualNorm/rhsNorm : residualNorm;
    norms.reset();
    Check(std::isfinite(relative) && relative<=certificate,"nodal wind: scaled physical residual failed");
    if(compareReference) {
      // Arithmetic consistency only. The individual physical residuals
      // above certify the solves. Both paths use a common deposit.
      const double rho=(relative+shadowResidual)*(rhsNorm>0. ? rhsNorm : 1.);
      Check(shadowFieldNorm<=rho+64.*std::numeric_limits<double>::epsilon()
                                  *K::Norm(Restrict(Mass(mid),true)),
            "ECSIM_NATIVE_AMR_SHADOW_FIELD");
    }
    std::optional<BoundedOpenMP::Timer> update(std::in_place,BoundedOpenMP::Phase::FieldUpdate);
    auto en=V::Axpy(C::Diff(mid,e),1.,mid);
    auto bn=fieldPartition ? V::Axpy(b,-dt,curlMid) : V::Axpy(b,-dt,Curl(mid));
    const auto jmid=fieldPartition ? V::Axpy(std::move(j0),1.,responseMid)
                                   : V::Axpy(std::move(j0),1.,Response(mid));
    // field_sums = owner: the work dots, the energy change and the six face
    // works as owner sums, combined in one Allgather. Rounded to double, or
    // kept in long double, exactly where the sequential sums are.
    double work,residualWork;
    long double dField;
    long double ownerTotals[9]{};
    if(ownedLayout) {
      ownerTotals[0]=ownedLayout->MasterDot(mid,jmid);
      ownerTotals[1]=ownedLayout->MasterDot(mid,residual);
      ownerTotals[2]=ownedLayout->Energy(mesh,en,e,bn,b);
      if(radiation) {
        const auto faces=radiation->WorkPartial(mid,ownedLayout->masters);
        std::copy(faces.begin(),faces.end(),ownerTotals+3);
      }
      ownedLayout->Combine(ownerTotals,9);
      work=dt*static_cast<double>(ownerTotals[0]);
      residualWork=2*static_cast<double>(ownerTotals[1])/fourPi;
      dField=ownerTotals[2]/(2*fourPi);
    } else {
      work=dt*C::Dot(mid,jmid);
      residualWork=2*C::Dot(mid,residual)/fourPi;
      dField=FieldEnergyChange(en,bn);
    }
    const double background=std::pow(tick*wallTick,3)*
        (P::Inner(settings.electric,settings.electric)+P::Inner(settings.magnetic,settings.magnetic))/(2*fourPi);
    const long double scale=std::max<long double>({background,std::abs(dField),
                                                  std::abs(work),1.e-300L});
    long double radiationWork=0.;
    if(radiation) {
      if(ownedLayout) for(int face=0;face<6;++face) outgoingFieldWork[face]=ownerTotals[3+face]*(dt/fourPi);
      else outgoingFieldWork=radiation->Work(mid,dt/fourPi);
      for(long double faceWork:outgoingFieldWork) radiationWork+=faceWork;
    }
    if(ownedLayout && StorageWitness())
      CheckOwnerSums(scaledRhs,rhsSquares,sr,residualSquares,mid,jmid,residual,en,bn,e,b,ownerTotals);
    fieldDefect=static_cast<double>(dField+work+radiationWork-residualWork)/scale;
    Check(std::isfinite(fieldDefect) && std::abs(fieldDefect)<=2e-11,
          "nodal wind: perturbation Maxwell work balance failed");
    // Keep the old scratch vectors alive through the stored update audit.
    // Swapping also avoids a full snapshot copy in non-shadow advances.
    e.swap(en);
    b.swap(bn);
    // Wall-treatment library: the sponge acts on the new fields, after the
    // audit above and before the mover fields and the publication below.
    if(!relaxNodes.empty()) ApplyRelaxation();
    // Compare full-step and stage changes on the same free degrees of
    // freedom. Fast sign-alternating fields can have small stage changes.
    if(gmres.diagnostics && !diagnosticPreviousE.empty() && !PIC::ThisThread) {
      long double fullEnergy=0.,stageEnergy=0.;
      for(auto index:free) {
        const long double full=e[index]-en[index];
        const long double stage=mid[index]-diagnosticOldStage[index];
        fullEnergy+=mesh.volume[index]*full*full;
        stageEnergy+=mesh.volume[index]*stage*stage;
      }
      std::fprintf(stderr,"ECSIM_GMRES_PARITY step=%llu full=%.17Lg midpoint=%.17Lg\n",
                   report.step+1,std::sqrt(fullEnergy),std::sqrt(stageEnergy));
    }
    maxE=0.; maxB=0.;
    for(double value:e) maxE=std::max(maxE,std::abs(value));
    for(double value:b) maxB=std::max(maxB,std::abs(value));
    update.reset();
    SetMoverFields();
    if(comoving) {
      sourceError=static_cast<double>(currentAudit[PerturbationRelative]-work)/scale;
      Check(std::isfinite(sourceError) && std::abs(sourceError)<=2e-11,
            "relative current: mover samples disagree with the field-visible work");
    }
    AuditResponse(jmid);
    Publish(en,bn);
    if(gmres.diagnostics) diagnosticPreviousE=std::move(en);
    if(ownedLayout && StorageWitness() && !ThisThread)
      std::printf("ECSIM_BOUNDED_OWNED_SHADOW_V1 step=%llu shadow_checks=%llu owner_sums=bounded\n",
                  static_cast<unsigned long long>(report.step+1),ownedLayout->shadowChecks);
  }

  void Sample(long slot,const double* x,double* electricOut,double* magneticOut) {
#ifdef AMPS_B1_PRESCRIBED_PULSE
    if(loaded) {
      try {loaded->GatherLoaded(slot,x,electricOut,magneticOut);}
      catch(const std::exception& error) {Check(false,error.what());}
      return;
    }
#endif
    if(BoundedOpenMP::Hybrid()) {
      // The slot map and field samples are immutable from publication to
      // the join. Only the individual claim byte is writable. No shared
      // increment or modification of the unordered map occurs in the push.
      const auto& index=std::as_const(sampleById);
      const auto found=index.find(slot);
      if(found==index.end() ||
         claims[found->second].exchange(1,std::memory_order_relaxed)!=0 ||
         !std::equal(samples[found->second].position.begin(),samples[found->second].position.end(),x)) {
        invalidClaim.store(true,std::memory_order_relaxed);
        std::fill_n(electricOut,3,0.);
        std::fill_n(magneticOut,3,0.);
        return;
      }
      const auto& sample=samples[found->second];
      std::copy(sample.midpointE.begin(),sample.midpointE.end(),electricOut);
      std::copy(sample.b.begin(),sample.b.end(),magneticOut);
      return;
    }
    auto& sample=samples[sampleById.at(slot)];
    Check(!sample.sampled && std::equal(sample.position.begin(),sample.position.end(),x),
          "nodal wind: repeated or stale midpoint particle sample");
    sample.sampled=true;
    ++dispatched;
    std::copy(sample.midpointE.begin(),sample.midpointE.end(),electricOut);
    std::copy(sample.b.begin(),sample.b.end(),magneticOut);
  }

  std::size_t LaunchOrdinal(long slot) const {
    const auto it=sampleById.find(slot);
    return it==sampleById.end() ? samples.size() : it->second;
  }

  void CheckClaims() const {
    int bad=invalidClaim.load(std::memory_order_relaxed) ||
        BoundedOpenMP::actualMoverWorkers!=nTotalThreadsOpenMP;
    for(std::size_t i=0;i<samples.size() && !bad;++i)
      bad=claims[i].load(std::memory_order_relaxed)!=1;
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Check(!bad,"ECSIM_BOUNDED_OPENMP_MOVER_CLAIM");
  }

  void Finish() const {
#ifdef AMPS_B1_PRESCRIBED_PULSE
    if(loaded) {
      try {FinishLoaded();}
      catch(const std::exception& error) {Check(false,error.what());}
      ++report.step;
      report.pushed=loaded->Pushed();
      report.iterations=loaded->Columns();
      report.relativeResidual=loaded->TrueResidual();
      return;
    }
#endif
    Check(BoundedOpenMP::Hybrid() || dispatched==static_cast<long long>(samples.size()),
          "ECSIM_COMPOSITE_NODAL_MOVER_COUNT_MISMATCH");
    long long count=BoundedOpenMP::Hybrid() ? static_cast<long long>(samples.size()) : dispatched;
    MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    ++report.step;
    report.pushed=count;
    report.iterations=solveColumns;
    report.restarts=solveRestarts;
    report.actions=solveActions;
    report.shadowFieldNorm=shadowFieldNorm;
    report.shadowResidual=shadowResidual;
    report.shadowMatrixError=shadowMatrixError;
    report.outgoingFieldWork=outgoingFieldWork;
    report.relativeResidual=relative;
    report.fieldDefect=fieldDefect;
    report.sourceDefect=sourceError;
    report.maxElectricPerturbation=maxE;
    report.maxMagneticPerturbation=maxB;
    report.laboratoryWork=currentAudit[LaboratoryWork];
    report.omittedWork=currentAudit[ShiftWork];
    for(int d=0;d<3;++d) report.omittedCurrent[d]=currentAudit[ShiftX+d];
    report.representedCharge=currentAudit[Charge];
    // These counts cover actual packed traversals and original-position
    // shape visits. The native route may prepare once beyond the last solve.
    if(StorageWitness())
      std::printf("ECSIM_BOUNDED_STORAGE rank=%d step=%llu shape_bytes=%zu curl_bytes=%zu "
                  "moment_shapes=%llu gather_shapes=%llu packed_curl_calls=%llu packed_transpose_calls=%llu\n",
                  ThisThread,report.step,particleShapes ? particleShapes->Bytes() : 0,
                  packedCurl ? packedCurl->Bytes() : 0,momentShapes,gatherShapes,curlCalls,transposeCalls);
  }
};

std::unique_ptr<Advance> state;

std::size_t LaunchOrdinal(long slot) {
  return state->LaunchOrdinal(slot);
}
void CheckClaims() {
  state->CheckClaims();
}

void Sample(long p,const double* x,double* electric,double* magnetic) {
  state->Sample(p,x,electric,magnetic);
}

void Step() {
  state->Step();
  Mover::LinkedParticleFields::sample=Sample;
}

void Finish() {state->Finish();}

#ifdef AMPS_B1_PRESCRIBED_PULSE
void ObserveLoaded(long slot,const double* velocity) {
  try {state->ObserveLoaded(slot,velocity);}
  catch(const std::exception& error) {Check(false,error.what());}
}
#endif
}

void Configure(const Settings& settings,bool native,bool shadow,bool periodicFixture=false) {
  Check(!state && !LinkedAdvance::step && !LinkedAdvance::afterExchange &&
        !Mover::LinkedParticleFields::sample,"ECSIM_COMPOSITE_NODAL_ADVANCE_ALREADY_SELECTED");
  const auto& execution=BoundedOpenMP::settings;
  if(execution.ownedField) {
    // Stage 3 (design section 9): field_partition = owned admits only the
    // configuration that is tested, refused here before any other check of
    // these settings can fire. The bounded_openmp keys are refused by the
    // parser (bounded_openmp.cpp); the drift chart after the geometry below.
    Check(native,"field_partition = owned requires ecsim_method: full_orbit method = native-constrained-amr");
    Check(settings.current==Current::Comoving,
          "field_partition = owned requires native_source: ecsim current = bounded-relative");
    Check(!shadow,"field_partition = owned requires native_source: ecsim compare_reference absent or off");
    Check(settings.magneticGather.reconstruction==BoundedMagnetic::Reconstruction::LevelLocal,
          "field_partition = owned requires bounded_magnetic: ecsim reconstruction = level-local");
    Check(settings.magneticGather.prescribedFaces==BoundedMagnetic::AllFaces,
          "field_partition = owned requires bounded_magnetic: ecsim boundary = prescribed");
    // The owned layout forms its own nodal B and applies the prescribed
    // masters only (bounded_owned_layout.h); it has no ghost-face scaling.
    Check(!settings.magneticGather.ghostFaces,
          "field_partition = owned requires bounded_magnetic: ecsim ghost absent or none");
    Check(settings.openFields,"field_partition = owned requires lunar_wind: setup field_boundary = characteristic");
    // The owned layout keeps every wall row (bounded_owned_layout.h).
    Check(settings.openFaces==63u,
          "field_partition = owned requires lunar_wind: setup characteristic_faces absent or all");
    Check(!SolverConfig::LinearSolverSelection().diagnostics,
          "field_partition = owned requires linear_solver: ecsim gmres_diagnostics absent or off");
    Check(nTotalThreads>=2,"field_partition = owned requires at least 2 MPI ranks");
#ifdef AMPS_B1_PRESCRIBED_PULSE
    Check(false,"field_partition = owned requires a build without AMPS_B1_PRESCRIBED_PULSE");
#endif
  }
  // Enforce the same capability contract for applications configuring
  // the linked solver through the typed API and through a runtime deck.
  Check(native || (!execution.threadedAssembly &&
                   (!execution.threadedOperator || execution.packedCurl)),
        "ECSIM_COMPOSITE_NODAL_INVALID_OPENMP_OPERATOR");
  // field_partition = distributed partitions the packed serial curl rows of
  // the native-constrained-amr advance only (bounded_field_storage.h).
  Check(!execution.distributedField || (native && execution.packedCurl && !execution.threadedOperator),
        "ECSIM_BOUNDED_FIELD_PARTITION_REQUIRES_NATIVE_PACKED_SERIAL_CURL");
  if(native) {
    // Step forms a total column budget from the two runtime integers.
    // Check the product before the first field step and before allocation.
    const int columns=LinearSolverSettings.MaxIterPerCall;
    const int restarts=LinearSolverSettings.MaxRestarts;
    Check(columns>0 && restarts>=0 && restarts<INT_MAX && columns<=INT_MAX/(restarts+1),
          "ECSIM_NATIVE_AMR_INVALID_GMRES_BUDGET");
  }
  Check(_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ &&
        _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
        _PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_ &&
        _PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_ &&
        _PIC_PARTICLE_MOVER__RELATIVITY_MODE_==_PIC_MODE_OFF_ &&
        _CUDA_MODE_==_OFF_ && (nTotalThreadsOpenMP==1 || BoundedOpenMP::Hybrid()) &&
        _SIMULATION_TIME_STEP_MODE_==_SINGLE_GLOBAL_TIME_STEP_ &&
        _PIC_BC__PERIODIC_MODE_==(periodicFixture ? _PIC_BC__PERIODIC_MODE_ON_ :
                                                    _PIC_BC__PERIODIC_MODE_OFF_),
        periodicFixture ? "ECSIM_B1_TORUS_REQUIRES_PERIODIC_SCALAR_NORM_FULL_ORBIT" :
                          "ECSIM_COMPOSITE_NODAL_REQUIRES_BOUNDED_SCALAR_NORM_FULL_ORBIT");
  if(periodicFixture)
    Check(!native && !shadow && !BoundedOpenMP::Hybrid() && !settings.fieldThroughAbsorbingSphere &&
          settings.current==Current::Laboratory && settings.electric==Vec{} &&
          settings.exteriorDrift==Vec{} && !settings.openFields && !setParticle_BC,
          "ECSIM_B1_TORUS_REQUIRES_CLOSED_LABORATORY_FIXTURE");
  Check(theta==.5 && LightSpeed==1. && E_conv==1. && B_conv==1. && length_conv==1. &&
        std::isfinite(dtTotal) && dtTotal>0.,
        "ECSIM_COMPOSITE_NODAL_REQUIRES_NORM_MIDPOINT");
  for(int sp=0;sp<nTotalSpecies;++sp) {
    // In single-global-step builds only slot zero is initialized. This
    // accessor resolves the same mode as cDataBlockAMR::GetLocalTimeStep
    // in the mover, including when sp is an ion in a two-species build.
    Check(ParticleWeightTimeStep::GetGlobalTimeStep(sp)==dtTotal,
          "ECSIM_COMPOSITE_NODAL_REQUIRES_GLOBAL_DT");
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
    Check(!GYROKINETIC::IsGuidingCenterSpecies(sp),"ECSIM_COMPOSITE_NODAL_REQUIRES_FULL_ORBIT_SPECIES");
#endif
  }
  Check(!DoDivECorrection && corrCoeff==0. && !GaussCorrection::Enabled() &&
        !MagneticDiffusion::Enabled() &&
        StandaloneRestart::phase==StandaloneRestart::Phase::Fresh &&
        !setB_center_BC && !setB_corner_BC && !setE_curr_BC && !setE_half_BC,
        "ECSIM_COMPOSITE_NODAL_UNSUPPORTED_EVOLUTION_OR_BOUNDARY_CALLBACK");
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  Check(!SpatialFilter::IsEnabled(),"ECSIM_COMPOSITE_NODAL_UNSUPPORTED_NATIVE_FILTER");
#endif
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  const auto& boundaries=Mesh::mesh->InternalBoundaryList;
  Check(boundaries.empty()==!settings.fieldThroughAbsorbingSphere,
        "ECSIM_COMPOSITE_NODAL_BODY_UNSUPPORTED");
  if(settings.fieldThroughAbsorbingSphere) {
    // The same full hexahedra, curl rows and electric volumes are used
    // inside and outside the obstacle. On an empty interior the particle
    // response vanishes, leaving the vacuum Maxwell update there. The
    // implicit current describes the full midpoint push as in the empty
    // box. Trajectory absorption truncates the drift at first contact
    // and transfers charge to the stationary contact ledger. Endpoint
    // absorption tests a cell only after the drift, and supplies no
    // first-contact position for that ledger.
    Check(boundaries.size()==1 && boundaries.front().BondaryType==_INTERNAL_BOUNDARY_TYPE_SPHERE_,
          "ECSIM_COMPOSITE_NODAL_REQUIRES_ONE_SPHERE");
    const auto* sphere=Mover::GetRegisteredInternalSphere();
    Check(sphere && sphere->ParticleSphereInteraction &&
          std::isfinite(sphere->Radius) && sphere->Radius>0.,
          "ECSIM_COMPOSITE_NODAL_INVALID_ABSORBER");
    for(int d=0;d<3;++d)
      Check(sphere->OriginPosition[d]-sphere->Radius>Mesh::mesh->xGlobalMin[d] &&
            sphere->OriginPosition[d]+sphere->Radius<Mesh::mesh->xGlobalMax[d],
            "ECSIM_COMPOSITE_NODAL_ABSORBER_INTERSECTS_WALL");
    Check(SphereMaterial::RelativePermittivity()==1. &&
          SphereParticleBoundary::Selection()==SphereParticleBoundary::Policy::Absorb,
          "ECSIM_COMPOSITE_NODAL_REQUIRES_FIELD_THROUGH_ABSORBER");
    if(SphereParticleBoundary::Geometry()==SphereParticleBoundary::GeometryModel::Trajectory)
      Check(InsulatingBodyCharge::Enabled() && InsulatingBodyCharge::initialized,
            "ECSIM_COMPOSITE_NODAL_TRAJECTORY_REQUIRES_CHARGE_STORE");
    else
      Check(!InsulatingBodyCharge::Enabled(),
            "ECSIM_COMPOSITE_NODAL_ENDPOINT_HAS_NO_CONTACT_CHARGE_STORE");
  }
#else
  Check(!settings.fieldThroughAbsorbingSphere,"ECSIM_COMPOSITE_NODAL_BODY_UNSUPPORTED");
#endif
#if _AMR__CUT_CELL__MODE_ == _AMR__CUT_CELL__MODE__ON_
  Check(CutCell::nBoundaryTriangleFaces==0,"ECSIM_COMPOSITE_NODAL_CUT_CELL_UNSUPPORTED");
#endif
  Mover::RequireECSIMFullOrbitMover();
  if(BoundedOpenMP::Hybrid()) {
    BoundedOpenMP::launchOrdinal=LaunchOrdinal;
    BoundedOpenMP::verifyMove=CheckClaims;
  }
  // Settings values and physical geometry are fixed for the lifetime of
  // this advance. Check all ranks choose the same field and inflow lifts.
  Check(!(settings.openFaces&~63u) && (!settings.openFields || settings.openFaces),
        "ECSIM_COMPOSITE_NODAL_INVALID_OPEN_FACES");
  // Wall-treatment library (experimental, added 2026-12-28). Periodic axes:
  // y and/or z on the bounded wind box, never with a face condition on that
  // axis, the owned partition or the periodic research fixture. Relaxation:
  // faces with a thickness and at least one nonzero strength, not on the
  // owned partition (its step has no sponge).
  {
    unsigned periodicFaces=0u;
    for(int d=0;d<3;++d) if(settings.periodicAxes&(1u<<d)) periodicFaces|=3u<<(2*d);
    Check(!(settings.periodicAxes&~6u),"wall treatment: only the y and z axes can be periodic");
    Check(!settings.periodicAxes || (!periodicFixture && !execution.ownedField &&
          !(settings.magneticGather.prescribedFaces&periodicFaces) &&
          !(settings.magneticGather.ghostFaces&periodicFaces) &&
          !(settings.openFields && (settings.openFaces&periodicFaces)) &&
          !(settings.relaxFaces&periodicFaces)),
          "wall treatment: a periodic axis cannot carry an open, ghost, prescribed or relaxation face, "
          "and needs field_partition = distributed or replicated");
    Check(!(settings.relaxFaces&~63u) && (settings.relaxFaces!=0)==(settings.relaxLayers>0) &&
          settings.relaxLayers>=0 && settings.relaxLayers<=16 &&
          settings.relaxElectric>=0. && settings.relaxElectric<=1. &&
          settings.relaxMagnetic>=0. && settings.relaxMagnetic<=.1 &&
          (!settings.relaxFaces || settings.relaxElectric>0. || settings.relaxMagnetic>0.) &&
          (!settings.relaxFaces || !execution.ownedField),
          "wall treatment: invalid relaxation layer settings");
  }
  std::array<double,23> selection{settings.electric[0],settings.electric[1],settings.electric[2],
      settings.magnetic[0],settings.magnetic[1],settings.magnetic[2],settings.exteriorDrift[0],
      settings.exteriorDrift[1],settings.exteriorDrift[2],double(settings.current),double(native),double(shadow),
      double(settings.fieldThroughAbsorbingSphere),double(settings.magneticGather.prescribedFaces),
      double(settings.magneticGather.reconstruction),double(settings.openFields),
      double(settings.magneticGather.ghostFaces),double(settings.openFaces),
      double(settings.periodicAxes),double(settings.relaxFaces),double(settings.relaxLayers),
      settings.relaxElectric,settings.relaxMagnetic};
  auto master=selection;
  MPI_Bcast(master.data(),master.size(),MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
  Check(selection==master && std::all_of(selection.begin(),selection.end(),[](double a){return std::isfinite(a);}) &&
        (settings.current==Current::Laboratory || settings.current==Current::Comoving),
        "ECSIM_COMPOSITE_NODAL_INVALID_OR_INCONSISTENT_SETTINGS");
  BoundedOpenMP::Timer setup(BoundedOpenMP::Phase::Setup);
  Geometry geometry(periodicFixture);
  geometry.periodicAxes=settings.periodicAxes;
  // The owned drift needs the mixed 2:1 chart (coarse and fine levels).
  if(execution.ownedField)
    Check(geometry.coarseWidth==2,"field_partition = owned requires lunar_wind: setup refined_width_km > 0");
  if(periodicFixture)
    Check((geometry.coarseWidth==1 && geometry.wallTick==4) ||
          (geometry.coarseWidth==2 && geometry.wallTick==8),
          "ECSIM_B1_TORUS_REQUIRES_COMPACT_PERIODIC_CHART");
  if(settings.fieldThroughAbsorbingSphere && geometry.coarseWidth>1) {
    // The sphere, all endpoint cells touching it and the centre-CIC
    // support of every trajectory impact must lie inside the fine
    // patch. Test a padded bounding box against the physical leaves.
    // No claim is made for a surface cutting a refinement interface.
    const auto* sphere=Mover::GetRegisteredInternalSphere();
    const double extent=sphere->Radius+geometry.tick;
    for(const auto& leaf:geometry.leaves) {
      if(leaf.width==1) continue;
      bool overlaps=true;
      for(int d=0;d<3;++d) {
        const double lower=geometry.origin[d]+geometry.tick*leaf.lower[d];
        overlaps=overlaps && lower<sphere->OriginPosition[d]+extent &&
            lower+geometry.tick*leaf.width>sphere->OriginPosition[d]-extent;
      }
      Check(!overlaps,"ECSIM_COMPOSITE_NODAL_ABSORBER_REQUIRES_FINE_CELL_CLEARANCE");
    }
    if(InsulatingBodyCharge::Enabled())
      for(int d=0;d<3;++d)
        Check(InsulatingBodyCharge::spacing[d]==geometry.tick &&
              InsulatingBodyCharge::origin[d]<sphere->OriginPosition[d]-extent &&
              InsulatingBodyCharge::regionUpper[d]>sphere->OriginPosition[d]+extent,
              "ECSIM_COMPOSITE_NODAL_CONTACT_STORE_MUST_COVER_FINE_STENCIL");
  }
  // The periodic research deck has one global base per species. The
  // individual multiplier therefore carries the same physical marker
  // number on either level. The bounded production policy continues to
  // require owner-weight conversion on its two-level meshes.
  const bool periodicGlobalWeights=periodicFixture &&
      _SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_;
  if(geometry.coarseWidth>1 && !periodicGlobalWeights)
    Check(ParticleWeightTransport::Enabled(),"ECSIM_COMPOSITE_NODAL_REQUIRES_CONSERVATIVE_WEIGHTS");
  // native_preconditioner and initial_guess = zero_perturbation are
  // implemented by the native-constrained-amr solve only.
  if(!native)
    Check(!SolverConfig::UsesNativeAmrOnlyOptions(SolverConfig::LinearSolverSelection()),
          "ECSIM_NATIVE_AMR_OPTION_OUTSIDE_NATIVE_AMR");
  if(native) {
    // The ordinary native block-Jacobi setting stays None here; this solve
    // selects its own preconditioner through native_preconditioner.
    Check(!BoundedFullOrbitFields::enabled && !ComovingCurrent::Enabled() &&
          LinearSolverSettings.Preconditioner==LinearSolverPreconditioner::None,
          "ECSIM_NATIVE_AMR_INCOMPATIBLE_LEGACY_POLICY");
    const auto length=LinearSolverSettings.MaxIterPerCall;
    const auto restarts=LinearSolverSettings.MaxRestarts;
    const std::array<int,2> local{length,restarts};
    auto agreed=local;
    MPI_Bcast(agreed.data(),agreed.size(),MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
    Check(agreed==local && length>0 && restarts>=0 && restarts<INT_MAX &&
          length<=INT_MAX/(restarts+1),"ECSIM_NATIVE_AMR_INVALID_GMRES_BUDGET");
  }
  try {
    state=std::make_unique<Advance>(settings,std::move(geometry),native,shadow);
  } catch(const std::invalid_argument& error) {
    Check(false,error.what());
  }
  if(!native) {
    LinkedAdvance::step=Step;
    LinkedAdvance::afterExchange=Finish;
  }
}

void Enable(const Settings& settings) {Configure(settings,false,false);}

void EnablePrescribedPulse(const Settings& settings,bool native,const PulseSpecification& spec) {
#ifdef AMPS_B1_PRESCRIBED_PULSE
  Check(settings.magneticGather.IsDefault(),"ECSIM_B1_REQUIRES_DEFAULT_MAGNETIC_GATHER");
  Check(!settings.openFields,"ECSIM_B1_REQUIRES_PINNED_FIELDS");
  if(native) NativeAMR::Enable(settings);
  else Enable(settings);
  try {state->InstallPulse(spec);}
  catch(const std::exception& error) {Check(false,error.what());}
#else
  Check(false,"ECSIM_B1_PRESCRIBED_PULSE_NOT_BUILT");
#endif
}

void EnableLoadedField(const Settings& settings,bool native,const LoadedSpecification& spec) {
#ifdef AMPS_B1_PRESCRIBED_PULSE
  // This research provider has its own gather and source space. Do not
  // acknowledge a magnetic policy that its loaded step cannot apply.
  Check(settings.magneticGather.IsDefault(),"ECSIM_B1_REQUIRES_DEFAULT_MAGNETIC_GATHER");
  Check(!settings.openFields,"ECSIM_B1_REQUIRES_PINNED_FIELDS");
  if(native) NativeAMR::Enable(settings);
  else Enable(settings);
  try {state->InstallLoaded(spec);}
  catch(const std::exception& error) {Check(false,error.what());}
  Mover::LinkedParticleFields::observeVelocity=ObserveLoaded;
#else
  Check(false,"ECSIM_B1_LOADED_NOT_BUILT");
#endif
}

void EnablePeriodicLoadedField(const Settings& settings,const LoadedSpecification& spec) {
#ifdef AMPS_B1_PRESCRIBED_PULSE
  Check(settings.magneticGather.IsDefault(),"ECSIM_B1_REQUIRES_DEFAULT_MAGNETIC_GATHER");
  // The linked mover reads midpoint samples directly from the torus
  // cochains. AMPS still owns the periodic list exchanges and particle
  // routing. Production field-selection paths retain their own layouts.
  Configure(settings,false,false,true);
  try {state->InstallLoaded(spec);}
  catch(const std::exception& error) {Check(false,error.what());}
  Mover::LinkedParticleFields::observeVelocity=ObserveLoaded;
#else
  Check(false,"ECSIM_B1_TORUS_NOT_BUILT");
#endif
}

void RecordLoadedArrival(bool delivered,std::uint64_t id,double q,
                         const std::array<double,3>& face,const std::array<double,3>& endpoint,
                         const std::array<double,3>& velocity,double age) {
#ifdef AMPS_B1_PRESCRIBED_PULSE
  try {state->RecordArrival(delivered,id,q,face,endpoint,velocity,age);}
  catch(const std::exception& error) {Check(false,error.what());}
#else
  Check(false,"ECSIM_B1_LOADED_NOT_BUILT");
#endif
}

void LoadedCellMean(const std::array<double,3>& lower,std::array<double,3>& electric,
                    std::array<double,3>& magnetic) {
#ifdef AMPS_B1_PRESCRIBED_PULSE
  state->LoadedMean(lower,electric,magnetic);
#else
  Check(false,"ECSIM_B1_LOADED_NOT_BUILT");
#endif
}
}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::NativeAMR {
namespace {bool enabled=false;}

void Enable(const BoundedCompositeNodal::Settings& settings,bool shadow) {
  BoundedCompositeNodal::Configure(settings,true,shadow);
  enabled=true;
}
bool Enabled() {return enabled;}
void PrepareNext() {BoundedCompositeNodal::state->Prepare();}
void Step() {BoundedCompositeNodal::Step();}
void Finish() {BoundedCompositeNodal::Finish();}
const BoundedCompositeNodal::StepReport& LastStep() {return BoundedCompositeNodal::LastStep();}
}
#else
void PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal::LoadedCellMean(
    const std::array<double,3>&,std::array<double,3>&,std::array<double,3>&) {
  exit(__LINE__,__FILE__,"ECSIM_B1_LOADED_NOT_BUILT");
}
void PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal::RecordLoadedArrival(
    bool,std::uint64_t,double,const std::array<double,3>&,const std::array<double,3>&,
    const std::array<double,3>&,double) {
  exit(__LINE__,__FILE__,"ECSIM_B1_LOADED_NOT_BUILT");
}
void PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal::EnableLoadedField(
    const Settings&,bool,const LoadedSpecification&) {
  exit(__LINE__,__FILE__,"ECSIM_B1_LOADED_NOT_BUILT");
}
void PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal::EnablePeriodicLoadedField(
    const Settings&,const LoadedSpecification&) {
  exit(__LINE__,__FILE__,"ECSIM_B1_TORUS_NOT_BUILT");
}
void PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal::EnablePrescribedPulse(
    const Settings&,bool,const PulseSpecification&) {
  exit(__LINE__,__FILE__,"ECSIM_B1_PRESCRIBED_PULSE_NOT_BUILT");
}
void PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal::Enable(const Settings&) {
  exit(__LINE__,__FILE__,"ECSIM_COMPOSITE_NODAL_REQUIRES_AMPS_LINKED_COCHAIN_PUSH_3D");
}
namespace PIC::FieldSolver::Electromagnetic::ECSIM::NativeAMR {
void Enable(const BoundedCompositeNodal::Settings&,bool) {
  exit(__LINE__,__FILE__,"ECSIM_NATIVE_AMR_REQUIRES_AMPS_LINKED_COCHAIN_PUSH_3D");
}
bool Enabled() {return false;}
void PrepareNext() {}
void Step() {}
void Finish() {}
const BoundedCompositeNodal::StepReport& LastStep() {return BoundedCompositeNodal::LastStep();}
}
#endif
