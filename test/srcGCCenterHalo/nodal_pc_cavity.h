// Bounded loaded cavity and optional absorbing-sphere control for the
// composite-nodal preconditioner study, in Gaussian NORM with c=1.
// All particle locations/velocities below are read from AMPS owner lists.
// The Lapenta mover, inter-rank exchange and particle weights are the linked
// ones. This driver only supplies the self-consistent midpoint fields and PEC
// row restriction that the general bounded-sphere solver will need.
#include "ecsim/sphere_material.h"
namespace NodalCavity {
namespace C=LinkedCochainAMR;
namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace P=LinkedCochainParticleWork;
namespace F=LinkedCochainCrossing;
namespace V=C::LinkedVacuum;
using C::Require;
using C::Values;
using N::Vector;
constexpr double dt=.125, guide=.08;
constexpr double density=6.25*.04/F::fourPi;   // omega_pe=2.5, |Omega_e|=2 and c=1
constexpr double half=.5*dt;
struct Marker {
  long ptr;
  Vector x,old,b,midE;
  double q,m,w;
  N::Row shape;
};
inline std::unordered_map<long,std::size_t> particleSlot;
inline std::vector<Marker> markers;

void Sample(long ptr,const double* x,double* e,double* b) {
  const auto& p=markers.at(particleSlot.at(ptr));
  Require(std::equal(p.x.begin(),p.x.end(),x),"bounded cavity: stale force gather");
  std::copy(p.midE.begin(),p.midE.end(),e);
  std::copy(p.b.begin(),p.b.end(),b);
}

// Optional numerical absorption control. Reuse the bounded application
// screen's analytic sphere, phase-space units and production callback.
// Fields occupy the entire box. No dielectric or surface-potential law
// follows from removing a plasma marker at the geometric surface.
inline cInternalSphericalData* body=nullptr;
inline Vector centre{8.125,7.875,4.125};
constexpr double radius=1.0625;
inline long localHits[2]{},initialCounts[2]{};
inline double localCharge[2]{},localKinetic=0.;
inline std::string prescribedImpact;
inline bool geometryComparison=false;
inline std::array<Vector,2> impactMoment{};
inline double ImpactWeight() { return density/64.; }

double Distance2(const Vector& x) {
  double value=0.;
  for(int d=0;d<3;++d) value+=(x[d]-centre[d])*(x[d]-centre[d]);
  return value;
}

int Contact(int spec,long ptr,double* x,double* v,double& interval,void* block,void* surface) {
  Require(surface==body && std::abs(Distance2({x[0],x[1],x[2]})-radius*radius)<1e-11,
          "bounded cavity: wrong geometric sphere contact");
  // For the prescribed path arm the event is sampled while the launch
  // marker still exists. The actual callback may execute on a different
  // rank from the cell containing the impact. The linked weight uses the
  // launch base. The fixture publishes a base of one on every block.
  const double q=prescribedImpact.empty() ? markers.at(particleSlot.at(ptr)).q
                                        : E::Units::ParticleChargeMass(spec).qCode;
  const double mass=prescribedImpact.empty() ? markers.at(particleSlot.at(ptr)).m
                                           : E::Units::ParticleChargeMass(spec).mCode;
  const double weight=prescribedImpact.empty() ? markers.at(particleSlot.at(ptr)).w :
      PIC::ParticleBuffer::GetIndividualStatWeightCorrection(PIC::ParticleBuffer::GetParticleDataPointer(ptr));
  const int result=E::SphereParticleBoundary::Interaction(spec,ptr,x,v,interval,block,surface);
  Require(result==_PARTICLE_DELETED_ON_THE_FACE_ && (!prescribedImpact.empty() || weight==ImpactWeight()),
          "bounded cavity: unexpected collected population or boundary policy");
  ++localHits[spec]; localCharge[spec]+=weight*q;
  for(int d=0;d<3 && !prescribedImpact.empty();++d) impactMoment[spec][d]+=weight*q*(x[d]-centre[d]);
  localKinetic+=.5*mass*weight*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
  return result;
}

std::string Setting(const char* name,const char* fallback) {
  // Enter the same numerical branch on every rank. A launcher with
  // inconsistent environments must fail before a gather or a collective.
  std::string local(F::Option(name,fallback)),root=local;
  int length=int(local.size());
  MPI_Bcast(&length,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  root.resize(length);
  MPI_Bcast(root.data(),length,MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  int ok=local==root;
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  Require(ok,"bounded cavity: inconsistent rank configuration");
  return root;
}

void ConfigureBody() {
  const auto selection=Setting("AMPS_CAVITY_BODY","off");
  prescribedImpact=Setting("AMPS_CAVITY_IMPACT","");
  const auto geometryInput=Setting("AMPS_CAVITY_SPHERE_MATERIAL","");
  geometryComparison=!geometryInput.empty();
  Require(!geometryComparison || (selection=="absorb" && prescribedImpact.empty()),
          "bounded cavity: geometry comparison requires its own sphere fixture");
  Require(prescribedImpact.empty() ||
          (selection=="absorb" && (prescribedImpact=="unequal" || prescribedImpact=="miss")),
          "bounded cavity: invalid prescribed impact configuration");
  if(selection=="off") return;
  Require(selection=="absorb","bounded cavity: unknown body model");
  if(geometryComparison) E::SphereMaterial::Configure(E::SphereMaterial::ReadInputFile(geometryInput));
  else E::SphereParticleBoundary::Select(E::SphereParticleBoundary::Policy::Absorb);
  cInternalSphericalData::SetGeneralSurfaceMeshParameters(8,16);
  PIC::BC::InternalBoundary::Sphere::Init();
  const auto descriptor=PIC::BC::InternalBoundary::Sphere::RegisterInternalSphere();
  body=static_cast<cInternalSphericalData*>(descriptor.BoundaryElement);
  body->SetSphereGeometricalParameters(centre.data(),radius);
  body->ParticleSphereInteraction=geometryComparison ? E::SphereParticleBoundary::Interaction : Contact;
  body->InjectionRate=nullptr; body->InjectionBoundaryCondition=nullptr; body->localResolution=nullptr;
}

void ConfigureParticles() {
  Require(PIC::nTotalSpecies==2 && std::string_view(PIC::Mover::EffectiveECSIMFullOrbitMover())=="Lapenta2017",
          "bounded cavity: a cold full-orbit ion/electron pair is required");
  F::dt=dt;
  PIC::ParticleWeightTimeStep::LocalTimeStep=F::Interval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  bool sawElectron=false,sawIon=false;
  for(int spec=0;spec<2;++spec) {
    const bool ion=PIC::MolecularData::GetElectricCharge(spec)>0.;
    sawIon|=ion; sawElectron|=!ion;
    PIC::GYROKINETIC::SetGuidingCenterSpecies(spec,false);
    PIC::MolecularData::SetMass((ion ? 1. : .04)/PIC::Units::Factors.Si2NoM,spec);
    PIC::MolecularData::SetElectricCharge((ion ? 1. : -1.)/PIC::Units::Factors.Si2NoQ,spec);
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec,1.);
    for(auto* block=PIC::Mesh::mesh->BranchBottomNodeList;block;block=block->nextBranchBottomNode)
      if(block->block && Physical(block)) block->block->SetLocalParticleWeight(1.,spec);
    Require(PIC::ParticleWeightTimeStep::GetGlobalTimeStep(spec)==dt,"bounded cavity: bad timestep");
  }
  Require(sawIon && sawElectron,"bounded cavity: wrong species charges");
  F::Transport::Enable();
}

void Load(const std::vector<C::Leaf>& leaves) {
  namespace PB=PIC::ParticleBuffer;
  ConfigureParticles();
  for(const auto& leaf:leaves) if(leaf.owner==PIC::ThisThread) {
    const double h=leaf.width*C::tick;
    for(unsigned corner=0;corner<8;++corner) {
      Vector x{}, velocity{};
      for(int d=0;d<3;++d)
        x[d]=leaf.lower[d]*C::tick+h*(.5+((corner>>d)&1 ? 1. : -1.)/std::sqrt(12.));
      if(body && Distance2(x)<=radius*radius) continue;
      auto* block=PIC::Mesh::mesh->findTreeNode(x.data());
      Require(block && block->Thread==PIC::ThisThread,"bounded cavity: wrong Gauss-site owner");
      for(int spec=0;spec<2;++spec) {
        ++initialCounts[spec];
        double weight=density*h*h*h/8;
        PB::InitiateParticle(x.data(),velocity.data(),&weight,&spec,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
      }
    }
  }
  if(body) {
    // A co-located neutral pair starts 1/64 beyond the north surface and
    // moves -1/32 along the guide in one unperturbed step. Each sign must
    // be removed at first contact; zero net collected charge alone is weak.
    Vector x=centre,v{0.,0.,-.25}; x[2]+=radius+1./64.;
    auto* block=PIC::Mesh::mesh->findTreeNode(x.data());
    if(block->Thread==PIC::ThisThread) for(int spec=0;spec<2;++spec) {
      double w=ImpactWeight(); ++initialCounts[spec];
      PB::InitiateParticle(x.data(),v.data(),&w,&spec,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,initialCounts,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
}

void ZeroFields(long,const double*,double* electric,double* magnetic) {
  std::fill_n(electric,3,0.);
  std::fill_n(magnetic,3,0.);
}

void RunGeometryComparison() {
  namespace PB=PIC::ParticleBuffer;
  ConfigureParticles();
  const auto path=Setting("AMPS_CAVITY_SPHERE_PATH","chord");
  Vector x=centre,v{};
  // The near-tangent chord has exterior endpoints. The upper shallow
  // path ends inside the sphere in an exterior cell. The lower oblique
  // path ends in an interior cell and gives different reflected
  // trajectories under a continued drift and a radial endpoint mirror.
  if(path=="chord") {
    x[0]-=15./256.;
    x[2]+=radius-1./1024.;
    v[0]=15./16.;
  } else if(path=="shallow") {
    x[2]+=radius+1./32.;
    v[2]=-.5;
  } else {
    Require(path=="oblique","bounded cavity: unknown geometry-comparison path");
    x[2]-=radius+1./32.;
    v={.25,0.,.5};
  }
  auto* block=PIC::Mesh::mesh->findTreeNode(x.data());
  Require(block,"bounded cavity: missing geometry-comparison launch");
  if(block->Thread==PIC::ThisThread) {
    int species=0;
    double weight=1.;
    PB::InitiateParticle(x.data(),v.data(),&weight,&species,nullptr,
                         _PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
  }
  PIC::Mover::LinkedParticleFields::sample=ZeroFields;
  E::SphereParticleBoundary::BeginSweep();
  PIC::Mover::MoveParticles();
  E::SphereParticleBoundary::EndSweep();
  PIC::Mover::LinkedParticleFields::sample=nullptr;
  PIC::Parallel::ExchangeParticleData();
  int count=0;
  double state[6]{};
  for(unsigned j=0;j<PIC::DomainBlockDecomposition::nLocalBlocks;++j) {
    auto* owner=PIC::DomainBlockDecomposition::BlockTable[j];
    if(owner->Thread!=PIC::ThisThread || owner->IsGhostNodeFlag) continue;
    for(int bin=0;bin<block_side*block_side*block_side;++bin)
      for(long p=owner->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
        ++count;
        PB::GetX(state,p);
        PB::GetV(state+3,p);
      }
  }
  MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,state,6,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(count<=1,"bounded cavity: duplicated geometry-comparison marker");
  if(!PIC::ThisThread) std::printf("SPHERE_GEOMETRY %s %s %d %d %.17g %.17g %.17g %.17g %.17g %.17g\n",
      E::SphereParticleBoundary::PolicyName(),
      E::SphereParticleBoundary::Geometry()==E::SphereParticleBoundary::GeometryModel::Endpoint
          ? "endpoint" : "trajectory",PIC::nTotalThreads,count,
      state[0],state[1],state[2],state[3],state[4],state[5]);
}

void RunPrescribedImpact(std::string_view patch,const N::Operator& mesh,
                         const std::vector<N::Leaf>& cells,const std::map<C::Index,std::size_t>& ids) {
  namespace PB=PIC::ParticleBuffer;
  ConfigureParticles();
  constexpr double gap=5./128., speed=.25;
  for(int spec=0;spec<2;++spec) {
    const bool ion=E::Units::ParticleChargeMass(spec).qCode>0.;
    // The axisymmetric sphere has two distinct contact sites. The ion
    // starts along +z, the electron on a 3-4-5 direction. Their radial
    // gap gives contact at t=5/32 (one quarter through push two).
    // Reversing the electron launch in the miss arm keeps it exterior.
    const Vector normal=ion ? Vector{0.,0.,1.} : Vector{0.,.6,.8};
    Vector x{},v{};
    for(int d=0;d<3;++d) {
      x[d]=centre[d]+(radius+gap)*normal[d];
      v[d]=(ion || prescribedImpact=="unequal" ? -speed : speed)*normal[d];
    }
    auto* block=PIC::Mesh::mesh->findTreeNode(x.data());
    Require(block,"bounded impact: missing launch block");
    if(block->Thread==PIC::ThisThread) {
      double representedWeight=ion ? .25 : .5;
      PB::InitiateParticle(x.data(),v.data(),&representedWeight,&spec,nullptr,
                          _PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
    }
  }
  PIC::Mover::LinkedParticleFields::sample=ZeroFields;
  std::array<Vector,2> previousFreeCurrent{};
  // Retain successive snapshots as signed charge and first moments.
  // Keep MPI owner counting independent of the callback count. A hit
  // must remove exactly one live marker, including on a remote rank.
  for(int step=0;step<=4;++step) {
    if(step) {
      E::SphereParticleBoundary::BeginSweep();
      PIC::Mover::MoveParticles();
      E::SphereParticleBoundary::EndSweep();
      PIC::Parallel::ExchangeParticleData();
    }
    long live[2]{};
    std::array<Vector,2> mobileMoment{},freeCurrent{};
    for(unsigned j=0;j<PIC::DomainBlockDecomposition::nLocalBlocks;++j) {
      auto* block=PIC::DomainBlockDecomposition::BlockTable[j];
      if(block->Thread!=PIC::ThisThread || block->IsGhostNodeFlag) continue;
      const double h=(block->xmax[0]-block->xmin[0])/block_side;
      for(int z=0;z<block_side;++z) for(int y=0;y<block_side;++y) for(int x=0;x<block_side;++x) {
        const int bin=x+block_side*(y+block_side*z);
        for(long p=block->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
          const int spec=PB::GetI(p);
          ++live[spec];
          Vector pos{},velocity{};
          PB::GetX(pos.data(),p); PB::GetV(velocity.data(),p);
          const double charge=E::Units::ParticleChargeMass(spec).qCode*
              block->block->GetLocalParticleWeight(spec)*
              PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(p));
          const C::Index lower{int((block->xmin[0]+x*h)/C::tick),
                               int((block->xmin[1]+y*h)/C::tick),
                               int((block->xmin[2]+z*h)/C::tick)};
          const auto cell=ids.at(lower);
          // For E=B=0 the midpoint rotation leaves v unchanged. Replay
          // the native nodal launch scatter dt S_p^T Qv. Its sum equals
          // dt Qv because the production hanging CIC row partitions unity.
          // An absorbed marker contributes only Q(x_hit-x_old) to the
          // physical dipole change. Comparing these evaluated quantities
          // detects the missing trajectory tail on an actual mover hit.
          const auto shape=mesh.Shape(cell,cells[cell],pos);
          Values deposited(mesh.volume.size());
          N::Operator::Scatter(shape,velocity,dt*charge,deposited);
          for(const auto& entry:shape)
            for(int d=0;d<3;++d) freeCurrent[spec][d]+=deposited[3*entry.first+d];
          for(int d=0;d<3;++d) mobileMoment[spec][d]+=charge*(pos[d]-centre[d]);
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,live,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for(int spec=0;spec<2;++spec) {
      long hits=localHits[spec];
      double retained[]={localCharge[spec],impactMoment[spec][0],impactMoment[spec][1],impactMoment[spec][2],
                         mobileMoment[spec][0],mobileMoment[spec][1],mobileMoment[spec][2],
                         previousFreeCurrent[spec][0],previousFreeCurrent[spec][1],previousFreeCurrent[spec][2]};
      MPI_Allreduce(MPI_IN_PLACE,&hits,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      MPI_Allreduce(MPI_IN_PLACE,retained,10,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      if(!PIC::ThisThread) std::printf(
          "F2_CONTACT patch=%.*s ranks=%d step=%d q=%.17g live=%ld hits=%ld charge=%.17g mx=%.17g my=%.17g mz=%.17g "
          "px=%.17g py=%.17g pz=%.17g jx=%.17g jy=%.17g jz=%.17g\n",
          int(patch.size()),patch.data(),PIC::nTotalThreads,step,E::Units::ParticleChargeMass(spec).qCode,
          live[spec],hits,retained[0],retained[1],retained[2],retained[3],retained[4],retained[5],retained[6],
          retained[7],retained[8],retained[9]);
    }
    previousFreeCurrent=freeCurrent;
  }
  PIC::Mover::LinkedParticleFields::sample=nullptr;
}

long double DotWide(const Values& a,const Values& b) {
  long double result=0.;
  for(std::size_t i=0;i<a.size();++i) result+=static_cast<long double>(a[i])*b[i];
  return result;
}

void Run(std::string_view patch) {
  namespace PB=PIC::ParticleBuffer;
  if(geometryComparison) {
    RunGeometryComparison();
    return;
  }
  const auto leaves=C::GetLeaves(body!=nullptr);
  Require(patch!="fine" || !prescribedImpact.empty(),
          "bounded cavity: uniform-fine mode expects a prescribed impact");
  std::vector<N::Leaf> cells;
  std::map<C::Index,std::size_t> ids;
  for(const auto& leaf:leaves) {
    bool inside=patch!="uniform";
    for(int d=0;d<3;++d) {
      const int start=d==0 && patch=="wall" ? 0 : 16;
      inside &= leaf.lower[d]>=start && leaf.lower[d]<start+32;
    }
    Require(leaf.width==(inside || patch=="fine" ? 2 : 4) && ids.emplace(leaf.lower,cells.size()).second,
            "bounded cavity: unexpected or duplicate physical leaf");
    cells.push_back({leaf.lower,leaf.width});
  }
  Require(cells.size()==(patch=="uniform" ? 4096 : patch=="fine" ? 32768 : 7680),
          "bounded cavity: incorrect AMR coverage");
  const N::Operator mesh(cells,C::tick,patch=="fine" ? 2 : 4);
  if(!prescribedImpact.empty()) {
    RunPrescribedImpact(patch,mesh,cells,ids);
    return;
  }
  const auto staticSource=Setting("AMPS_CAVITY_STATIC_SOURCE","off");
  const bool staticHold=staticSource!="off";
  Require(!staticHold || (!body && patch!="wall" &&
          (staticSource=="present" || staticSource=="omitted" || staticSource=="reversed")),
          "bounded cavity: invalid manufactured static source control");
  const auto gather=Setting("AMPS_NODAL_B_GATHER","volume");
  Require(gather=="volume" || gather=="affine","bounded cavity: unknown B gather");
  const auto affine=gather=="affine" ? mesh.AffineMagneticProjection(cells,{}) : std::vector<N::Row>{};
  const auto sign=Setting("AMPS_CAVITY_SIGN","2");
  Require(sign=="2" || sign=="-2" || sign=="1" || sign=="-1","bounded cavity: invalid signed amplitude");
  const double amplitude=(staticHold ? 0x1p-20 : 1.25e-5*guide)*std::stoi(std::string(sign));
  if(!staticHold) Load(leaves);
  Values e(mesh.volume.size()),b(3*leaves.size());
  std::vector<std::size_t> free;
  const double pi=std::acos(-1.);
  for(std::size_t n=0;n<mesh.nodes.size();++n) for(int axis=0;axis<3;++axis) {
    auto p=mesh.nodes[n];
    bool prescribed=false;
    for(int d=0;d<3;++d) prescribed|=(axis!=d && (p[d]==0 || p[d]==64));
    if(prescribed) continue;
    free.push_back(3*n+axis);
    if(!staticHold && axis==1) e[3*n+axis]=amplitude*std::sin(pi*p[0]/64)*std::sin(pi*p[2]/64);
  }
  if(staticHold) {
    // Manufacture one column of D^-1 H^T V, where H is the geometric
    // cell divergence. The selected cell and the support of its column
    // lie strictly within a uniform region. At each of its eight
    // independent corners the coefficient is a common scalar times the
    // signed outward normal in each Cartesian component. The resulting
    // local weak gradient has zero discrete curl (the uniform difference
    // and transverse averaging commute), and zero tangential wall data.
    // Normalize the column to +/-amplitude per component. The control
    // represents the corresponding discrete stationary charge. It
    // exercises equilibrium wiring without choosing a physical surface
    // charge scatter or applying a mixed-grid Gauss correction.
    const int width=patch=="uniform" ? 4 : 2;
    const auto cell=ids.at({32,32,32});
    Require(cells[cell].width==width,"bounded static hold: wrong source support");
    const double scale=staticSource=="present" ? amplitude : staticSource=="reversed" ? -amplitude : 0.;
    for(unsigned corner=0;corner<8;++corner) {
      const auto& trace=mesh.CornerTrace(cell)[corner];
      Require(trace.size()==1 && trace.begin()->second==1.,"bounded static hold: source on a trace constraint");
      for(int d=0;d<3;++d) e[3*trace.begin()->first+d]=(corner&(1u<<d) ? scale : -scale);
    }
    const auto curl=mesh.Curl(e);
    for(double component:curl) Require(component==0.,"bounded static hold: nonzero initial curl");
  }
  Require(patch!="central" || free.size()==20571,"bounded cavity: wrong count of PEC free components");
  const auto restrict=[&](const Values& full) {
    Values u(free.size());
    for(std::size_t i=0;i<u.size();++i) u[i]=full[free[i]];
    return u;
  };
  const auto lift=[&](const Values& u) {
    Values full(e.size());
    for(std::size_t i=0;i<u.size();++i) full[free[i]]=u[i];
    return full;
  };
  const auto mass=[&](Values x) {
    for(std::size_t i=0;i<x.size();++i) x[i]*=mesh.volume[i];
    return x;
  };
  const auto volume=restrict(mesh.volume);
  const auto arm=Setting("AMPS_CAVITY_PC","volume");
  Require(arm=="volume" || arm=="C-point" || arm=="C-patch","bounded cavity: unknown preconditioner");
  Require(!staticHold || arm=="volume","bounded static hold: expected electric-volume preconditioner");
  std::unique_ptr<NodalCavityCycle::Cycle> cycle;
  if(arm!="volume") {
    const char* file=std::getenv("AMPS_CAVITY_CYCLE_FILE");
    Require(file && *file,"bounded cavity: no frozen Galerkin hierarchy");
    cycle=std::make_unique<NodalCavityCycle::Cycle>(file,arm=="C-patch",body!=nullptr,mesh.nodes,free,dt,guide,density);
  }
  // The omitted-source arm has zero field. Use the original nonzero
  // source scale for its work receipt as well, independent of the fault.
  const double w0=staticHold ? 24.*amplitude*amplitude*std::pow(patch=="uniform" ? 1. : .5,3)/(2*F::fourPi)
                              : double(DotWide(e,mass(e)))/(2*F::fourPi);
  FILE* hist=!PIC::ThisThread ? std::fopen("cavity.f64","wb") : nullptr;
  if(!PIC::ThisThread) {
    Require(hist,"bounded cavity: cannot open history");
    double header[]={1.,double(e.size()),double(b.size()),amplitude,dt,double(free.size())};
    V::Write(hist,header,6);
    for(const auto& cell:cells) {
      double row[]={cell.lower[0]*C::tick,cell.lower[1]*C::tick,cell.lower[2]*C::tick};
      V::Write(hist,row,3);
    }
    V::Write(hist,e.data(),e.size()); V::Write(hist,b.data(),b.size());
    std::printf("PC_CAVITY patch=%.*s gather=%.*s cells=%zu free=%zu ranks=%d amplitude=%.17g W0=%.17g\n",
                int(patch.size()),patch.data(),int(gather.size()),gather.data(),cells.size(),free.size(),PIC::nTotalThreads,amplitude,w0);
  }
  const auto collect=[&]() {
    if(staticHold) return 0.L;
    Values nodalB=affine.empty() ? mesh.MagneticNodes(b) : Values(e.size());
    for(std::size_t n=0;n<affine.size();++n) for(auto [l,w]:affine[n])
      for(int d=0;d<3;++d) nodalB[3*n+d]+=w*b[3*l+d];
    markers.clear(); particleSlot.clear();
    long double energy=0.;
    long counts[2]{};
    double surfaceSupport=0.;
    for(unsigned j=0;j<PIC::DomainBlockDecomposition::nLocalBlocks;++j) {
      auto* block=PIC::DomainBlockDecomposition::BlockTable[j];
      if(block->Thread!=PIC::ThisThread || block->IsGhostNodeFlag) continue;
      for(int k=0;k<block_side;++k) for(int y=0;y<block_side;++y) for(int x=0;x<block_side;++x) {
        const int bin=x+block_side*(y+block_side*k);
        const double h=(block->xmax[0]-block->xmin[0])/block_side;
        const C::Index lower{int((block->xmin[0]+x*h)/C::tick),int((block->xmin[1]+y*h)/C::tick),
                             int((block->xmin[2]+k*h)/C::tick)};
        const auto l=ids.at(lower);
        for(long ptr=block->block->FirstCellParticleTable[bin];ptr!=-1;ptr=PB::GetNext(ptr)) {
          Require(particleSlot.emplace(ptr,markers.size()).second,"bounded cavity: duplicate marker");
          auto& m=markers.emplace_back();
          m.ptr=ptr; PB::GetX(m.x.data(),ptr); PB::GetV(m.old.data(),ptr);
          const int spec=PB::GetI(ptr);
          const auto u=E::Units::ParticleChargeMass(spec);
          ++counts[spec]; m.q=u.qCode; m.m=u.mCode;
          m.w=block->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(ptr));
          m.shape=mesh.Shape(l,cells[l],m.x);
          if(body) {
            Require(Distance2(m.x)>=radius*radius,"bounded cavity: surviving marker inside sphere");
            // Positive response of exterior particles on field masters
            // inside the sphere: pruning these rows would silently change
            // the field-current coupling on the first occupied layer.
            for(auto [node,w]:m.shape) {
              Vector pos{};
              for(int d=0;d<3;++d) pos[d]=C::tick*mesh.nodes[node][d];
              if(Distance2(pos)<radius*radius) surfaceSupport+=m.w*w*w*m.q*m.q/m.m;
            }
          }
          m.b=N::Operator::Gather(m.shape,nodalB); m.b[2]+=guide;
          energy+=.5L*m.w*m.m*P::Inner(m.old,m.old);
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,counts,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    long hits[]={localHits[0],localHits[1]};
    MPI_Allreduce(MPI_IN_PLACE,hits,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for(int spec=0;spec<2;++spec)
      Require(counts[spec]+hits[spec]==initialCounts[spec] &&
              (body || counts[spec]==long(8*cells.size())),"bounded cavity: species loss or duplication");
    if(body) {
      MPI_Allreduce(MPI_IN_PLACE,&surfaceSupport,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      Require(surfaceSupport>0.,"bounded cavity: no exterior response at an interior master");
    }
    MPI_Allreduce(MPI_IN_PLACE,&energy,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return energy;
  };
  long double kinetic=collect(),prefixF=0.,prefixK=0.;
  if(hist) std::printf("PC_CAVITY_LOAD body=%s counts=%ld,%ld kinetic=%.17Lg\n",
                       body ? "absorb" : "off",initialCounts[0],initialCounts[1],kinetic);
  double previousCollected=0.;
  for(int step=1;step<=(staticHold ? 8 : 4);++step) {
    // H gathers the actual moving-particle midpoint electric field. Scatter
    // q W R(v^n + s q/m H E) with H^T. The homogeneous tangential lift Q
    // removes prescribed rows only; normal wall E still receives current.
    const auto current=[&](const Values* trial) {
      Values j(e.size());
      for(const auto& m:markers) {
        const double a=half*m.q/m.m;
        auto z=trial ? N::Operator::Gather(m.shape,*trial) : m.old;
        auto t=m.b;
        for(int d=0;d<3;++d){t[d]*=a; if(trial) z[d]*=a;}
        N::Operator::Scatter(m.shape,P::Rotate(z,t),m.q*m.w,j);
      }
      V::OwnerMass::Sum(j);
      return j;
    };
    const auto j0=current(nullptr);
    const auto f=restrict(V::Axpy(V::Axpy(mass(e),half,mesh.CurlTranspose(b)),-F::fourPi*half,j0));
    const auto action=[&](const Values& x) {
      const auto u=lift(x);
      return restrict(V::Axpy(V::Axpy(mass(u),half*half,mesh.CurlTranspose(mesh.Curl(u))),
                              F::fourPi*half,current(&u)));
    };
    // A stricter internal trigger guarantees both norms up to the volume
    // ratio. Recompute and check the actual pair at the accepted midpoint.
    const auto extremes=std::minmax_element(volume.begin(),volume.end());
    const double trigger=.9*4.5e-14*std::sqrt(*extremes.first / *extremes.second);
    int applications=0;
    const auto solution=F::Solve(action,f,restrict(e),60,1200,trigger,
        [&](const Values& y){return C::Diff(f,action(y));},[&](Values r){
          ++applications;
          if(cycle) return cycle->Apply(r);
          for(std::size_t i=0;i<r.size();++i) r[i]/=volume[i];
          return r;
        });
    Require(applications==solution.iterations && (applications>0 || staticHold),
            "bounded cavity: preconditioner bypass");
    if(!PIC::ThisThread) std::printf("PC_CAVITY_ARM step=%d applied=%.*s calls=%d\n",
        step,int(arm.size()),arm.data(),applications);
    const auto mid=lift(solution.midpoint),r=C::Diff(f,action(solution.midpoint));
    long double rw=0.,fw=0.;
    for(std::size_t i=0;i<r.size();++i) {rw+=r[i]*r[i]/volume[i]; fw+=f[i]*f[i]/volume[i];}
    Require(F::Norm(r)<=4.5e-14*F::Norm(f) && rw<=4.5e-14L*4.5e-14L*fw,"bounded cavity: original rows missed certificate");
    auto en=V::Axpy(C::Diff(mid,e),1.,mid),bn=V::Axpy(b,-dt,mesh.Curl(mid));
    const auto jm=V::Axpy(j0,1.,current(&mid));
    const long double work=dt*DotWide(mid,jm),residual=-2*DotWide(solution.midpoint,r)/F::fourPi;
    long double field=DotWide(C::Diff(en,e),mass(V::Axpy(en,1.,e)));
    for(std::size_t l=0;l<cells.size();++l) for(int a=0;a<3;++a) {
      const auto i=3*l+a;
      field+=static_cast<long double>(bn[i]-b[i])*mesh.CellVolume(l)*
          (bn[i]+b[i]+(a==2 && !staticHold ? 2*guide : 0.));
    }
    field/=2*F::fourPi;
    if(!staticHold) {
      for(auto& m:markers) m.midE=N::Operator::Gather(m.shape,mid);
      PIC::Mover::LinkedParticleFields::sample=Sample;
      if(body) E::SphereParticleBoundary::BeginSweep();
      PIC::Mover::MoveParticles();
      if(body) E::SphereParticleBoundary::EndSweep();
      PIC::Mover::LinkedParticleFields::sample=nullptr;
      PIC::Parallel::ExchangeParticleData();
    }
    e=std::move(en); b=std::move(bn);
    const auto nextK=collect();
    double removed=localKinetic;
    if(body) {
      MPI_Allreduce(MPI_IN_PLACE,&removed,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      long nh[]={localHits[0],localHits[1]};
      double charge[]={localCharge[0],localCharge[1]};
      MPI_Allreduce(MPI_IN_PLACE,nh,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      MPI_Allreduce(MPI_IN_PLACE,charge,2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      for(int spec=0;spec<2;++spec)
        Require(nh[spec]==1 && std::abs(charge[spec]-ImpactWeight()*E::Units::ParticleChargeMass(spec).qCode)
                <=1e-13*ImpactWeight(),"bounded cavity: incorrect per-species collection");
      if(hist) std::printf("PC_SPHERE step=%d hits=%ld,%ld Q=%.17g,%.17g K_abs=%.17g\n",
                           step,nh[0],nh[1],charge[0],charge[1],removed);
    }
    const long double df=field+work-residual,dk=nextK-kinetic+(removed-previousCollected)-work;
    previousCollected=removed;
    kinetic=nextK; prefixF+=df; prefixK+=dk;
    if(hist) {
      V::Write(hist,e.data(),e.size()); V::Write(hist,b.data(),b.size());
      std::printf("PC_CAVITY_STEP step=%d columns=%d dF=%.17Lg dK=%.17Lg prefixF=%.17Lg prefixK=%.17Lg work=%.17Lg residualWork=%.17Lg\n",
          step,solution.iterations,df/w0,dk/w0,prefixF/w0,prefixK/w0,work/w0,residual/w0);
    }
    for(const auto value:{df,dk,df+dk,prefixF,prefixK,prefixF+prefixK})
      Require(std::abs(value)<=1e-10L*w0,"bounded cavity: wave-scale signed energy defect");
  }
  if(hist) Require(!std::fclose(hist),"bounded cavity: cannot close history");
}
} // namespace NodalCavity
