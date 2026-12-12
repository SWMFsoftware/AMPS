// Included by the scalar NORM centre-halo application. Its bounded and
// periodic cases share the edge/face Maxwell equations. The topology
// changes the relation from leaf cochains to independent fields. The
// particle buffer, Lapenta2017 mover, weight transfer and migration all
// use the AMPS paths.

namespace LinkedCochainCrossing {
namespace C = LinkedCochainAMR;
namespace V = C::LinkedVacuum;
namespace P = LinkedCochainParticleWork;
namespace Particle = PIC::ParticleBuffer;
namespace Transport = PIC::FieldSolver::Electromagnetic::ECSIM::ParticleWeightTransport;
using C::Require;
using C::Values;
using P::Vector;
constexpr unsigned markerCount = 8;
constexpr double population = 1./64;
constexpr double fourPi = 12.56637061435917295385;
double dt = .125;

struct Settings {
  std::string_view geometry, loading, weights, fault;
  int direction, steps, budget;
};

std::string_view Option(const char* name, const char* defaultValue) {
  const auto* value = std::getenv(name);
  return value ? value : defaultValue;
}

Settings ReadSettings(bool mixed) {
  Settings s{Option("AMPS_COUPLED_GEOMETRY","x"), Option("AMPS_COUPLED_LOADING","driven"),
    Option("AMPS_COUPLED_WEIGHTS","equal"), Option("AMPS_COUPLED_FAULT","none"),
    Option("AMPS_COUPLED_DIRECTION","+")== "+" ? 1 : -1, 4, 120};
  const auto timestep = Option("AMPS_COUPLED_DT","base");
  const auto direction = Option("AMPS_COUPLED_DIRECTION","+");
  Require(timestep=="base" || timestep=="half","coupled AMR: invalid dt selection");
  Require(direction=="+" || direction=="-","coupled AMR: invalid launch direction");
  Require(s.geometry=="x" || s.geometry=="y" || s.geometry=="z" ||
          s.geometry=="edge" || s.geometry=="corner" ||
          (periodicCrossing && s.geometry=="patch"),"coupled AMR: invalid geometry");
  Require(s.loading=="neutral" || s.loading=="driven" || s.loading=="vacuum",
          "coupled AMR: invalid loading");
  Require(s.weights=="equal" || (mixed && (s.weights=="large-fine" || s.weights=="large-coarse")),
          "coupled AMR: invalid weight contrast");
  Require(s.fault=="none" || s.fault=="old-electric" || s.fault=="drop-k" ||
          s.fault=="drop-fold" || s.fault=="magnetic-y" || s.fault=="duplicate" ||
          s.fault=="stale" || s.fault=="cap" || s.fault=="disable-weight" ||
          s.fault=="drop-4pi" || s.fault=="reverse-electron" || s.fault=="wrong-trace" ||
          (periodicCrossing && s.fault=="drop-wrap"),"coupled AMR: unknown fault");
  dt = timestep=="base" ? .125 : .0625;
  s.steps = timestep=="base" ? 4 : 8;
  if (s.fault=="cap") s.budget=1;
  return s;
}

double Interval(int, Block*) { return dt; }

unsigned Id(long p) {
  unsigned id = 0;
  std::memcpy(&id,Particle::GetParticleDataPointer(p)+LinkedAMRParticleCrossing::marker_id_offset,sizeof(id));
  Require(id<markerCount,"coupled AMR: marker ID out of range");
  return id;
}

struct Marker {
  Vector x{}, old{}, b{}, e{};
  double q=0, m=0, w=0;
  int leaf=-1;
  long ptr=-1;
  std::vector<P::BasisValue> basis;
};

using Markers = std::array<Marker,markerCount>;

void InitializeParticles(const Settings& s) {
  Require(_SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ &&
          _INDIVIDUAL_PARTICLE_WEIGHT_MODE_==_INDIVIDUAL_PARTICLE_WEIGHT_ON_ &&
          std::string_view(PIC::Mover::EffectiveECSIMFullOrbitMover())=="Lapenta2017",
          "coupled AMR: requires scalar Lapenta and corrected local weights");
  std::array<int,2> species{-1,-1};
  for (int i=0;i<PIC::nTotalSpecies;++i) {
    PIC::GYROKINETIC::SetGuidingCenterSpecies(i,false);
    const double signedCharge=PIC::MolecularData::GetElectricCharge(i);
    if (signedCharge!=0.) species[signedCharge>0.]=i;
  }
  Require(species[0]>=0 && species[1]>=0,"coupled AMR: missing charged species pair");
  PIC::ParticleWeightTimeStep::LocalTimeStep=Interval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  for (unsigned sign=0;sign<species.size();++sign) {
    const int spec=species[sign];
    const double mass=sign ? 25. : 1.;
    const double charge=sign ? 1. : -1.;
    PIC::MolecularData::SetElectricCharge(charge/PIC::Units::Factors.Si2NoQ,spec);
    PIC::MolecularData::SetMass(mass/PIC::Units::Factors.Si2NoM,spec);
    const auto units=PIC::FieldSolver::Electromagnetic::ECSIM::Units::ParticleChargeMass(spec);
    Require(std::abs(units.qCode-charge)<=2e-15 && std::abs(units.mCode-mass)<=5e-14 &&
            PIC::ParticleWeightTimeStep::GetGlobalTimeStep(spec)==dt,
            "coupled AMR: incorrect solver-unit particle parameters");
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec,2.);
    for(auto* node=PIC::Mesh::mesh->BranchBottomNodeList;node;node=node->nextBranchBottomNode) {
      if(!node->block || !Physical(node)) continue;
      const bool fine=(node->xmax[0]-node->xmin[0])/block_side==.5;
      const double base=((fine && s.weights=="large-fine") ||
                         (!fine && s.weights=="large-coarse")) ? 8. : 2.;
      node->block->SetLocalParticleWeight(base,spec);
    }
  }
  const bool runtimePolicy=PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies::Configured();
  if (runtimePolicy) Require(s.fault!="disable-weight","weight fault requires the fixture's default transport selection");
  else if (s.fault!="disable-weight") Transport::Enable();
  if (s.loading=="vacuum") return;

  const unsigned axis=s.geometry=="y" ? 1 : s.geometry=="z" ? 2 : 0;
  for (unsigned site=0;site<4;++site) {
    Vector x{}, velocity{};
    x[axis]=4.-s.direction*(1./64+(dt==.0625 ? 1./256 : 0.));
    x[(axis+1)%3]=site<2 ? 13./8 : 19./8;
    x[(axis+2)%3]=site%2==0 ? 11./8 : 21./8;
    if (site==0 && (s.geometry=="edge" || s.geometry=="corner")) {
      x[1]=4.-1./16;
      x[2]=s.geometry=="edge" ? 13./8 : 4.-1./16;
    }
    velocity[axis]=s.direction/4.;
    if (periodicCrossing) {
      // Put the marker half a drift away from the crossing. The dyadic
      // coordinates avoid a restart or ownership decision at a floating
      // point tie. Transverse seam controls cross several axes at once.
      const double gap=dt/8.;
      for (unsigned d=0;d<3;++d) {
        if (d!=axis && s.geometry!="corner" && !(d==1 && s.geometry=="edge")) continue;
        x[d]=s.geometry=="patch" ? 4.-s.direction*gap :
             s.direction>0 ? xmax[d]-gap : xmin[d]+gap;
        velocity[d]=s.direction/4.;
      }
      if (s.geometry=="patch") {
        x[1]+=4.;
        x[2]+=4.;
      }
    }
    auto* owner=PIC::Mesh::mesh->findTreeNode(x.data());
    Require(owner && Physical(owner),"coupled AMR: invalid launch owner");
    if(owner->Thread!=PIC::ThisThread) continue;
    for (unsigned sign=0;sign<2;++sign) {
      int spec=species[sign];
      const unsigned id=2*site+sign;
      auto initial=velocity;
      if(id==0 && s.loading=="driven") {
        if (periodicCrossing) initial[(axis+1)%3]+=1./16;
        else initial[(axis+1)%3]=1./16;
      }
      double correction=population/owner->block->GetLocalParticleWeight(spec);
      const auto p=Particle::InitiateParticle(x.data(),initial.data(),&correction,&spec,nullptr,
                                              _PIC_INIT_PARTICLE_MODE__ADD2LIST_,owner);
      std::memcpy(Particle::GetParticleDataPointer(p)+LinkedAMRParticleCrossing::marker_id_offset,
                  &id,sizeof(id));
    }
  }
}

Markers ReadMarkers(const std::vector<C::Leaf>& leaves, bool vacuum) {
  Markers result;
  std::array<int,markerCount> counts{};
  for (unsigned j=0;j<PIC::DomainBlockDecomposition::nLocalBlocks;++j) {
    auto* block=PIC::DomainBlockDecomposition::BlockTable[j];
    if (periodicCrossing && !Physical(block)) continue;
    for (int k=0;k<block_side;++k) for (int y=0;y<block_side;++y) for (int x=0;x<block_side;++x) {
      const int bin=x+block_side*(y+block_side*k);
      for (long p=block->block->FirstCellParticleTable[bin];p!=-1;p=Particle::GetNext(p)) {
        const auto id=Id(p);
        Require(counts[id]++==0 && !vacuum,"coupled AMR: duplicate or unexpected marker");
        auto& m=result[id];
        m.ptr=p;
        Particle::GetX(m.x.data(),p);
        Particle::GetV(m.old.data(),p);
        const int spec=Particle::GetI(p);
        const auto units=PIC::FieldSolver::Electromagnetic::ECSIM::Units::ParticleChargeMass(spec);
        m.q=units.qCode;
        m.m=units.mCode;
        m.w=Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p))*
          block->block->GetLocalParticleWeight(spec);
        Require(m.w==population,"coupled AMR: represented population changed");
        int ix=0,iy=0,iz=0;
        Require(block->Thread==PIC::ThisThread && PIC::Mesh::mesh->findTreeNode(m.x.data())==block &&
                PIC::Mesh::mesh->FindCellIndex(m.x.data(),ix,iy,iz,block,false)>=0 &&
                ix==x && iy==y && iz==k,"coupled AMR: marker not on its physical owner list");
        for(size_t l=0;l<leaves.size();++l) {
          const auto& leaf=leaves[l];
          bool contains=true;
          for(int d=0;d<3;++d) contains &= leaf.lower[d]*C::tick<=m.x[d] &&
                                       m.x[d]<(leaf.lower[d]+leaf.width)*C::tick;
          if(contains) {m.leaf=l; break;}
        }
        Require(m.leaf>=0 && leaves[m.leaf].owner==PIC::ThisThread,"coupled AMR: fine leaf owner missing");
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,counts.data(),markerCount,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for(int n:counts) Require(n==(vacuum?0:1),"coupled AMR: lost or duplicated marker in global lists");
  return result;
}

const Markers* activeMarkers=nullptr;
void Sample(long p,const double* position,double* electric,double* magnetic) {
  const auto& m=activeMarkers->at(Id(p));
  Require(m.ptr==p && std::equal(m.x.begin(),m.x.end(),position),"coupled AMR: stale position at push");
  std::copy(m.e.begin(),m.e.end(),electric);
  std::copy(m.b.begin(),m.b.end(),magnetic);
}

void PushSampled(const Markers& markers, bool dropWrap=false) {
  // The sampler is active only for the synchronous mover sweep. Published
  // owner weights remain frozen until the ordinary mover has placed every
  // marker into its destination list. The next deposit reads after exchange.
  activeMarkers=&markers;
  PIC::Mover::LinkedParticleFields::sample=Sample;
  PIC::Mover::MoveParticles();
  PIC::Mover::LinkedParticleFields::sample=nullptr;
  activeMarkers=nullptr;
  PIC::Parallel::ExchangeParticleData();
  if (periodicCrossing && !dropWrap) PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();
}

PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicFieldKeys FieldKeys() {
  if (periodicCrossing) return {{64,64,64},{}};
  return {};
}

// j0 and K both use the same fixed positions and old magnetic field as
// the subsequent midpoint velocity kick. The scatter is an integrated
// dual: there is no cell-volume division or multiplication on leaf copies.
Values Current(const C::Complex& mesh,const Markers& markers,const Values* field,
               bool response, int sign, std::string_view fault) {
  Values global(mesh.degrees[1].keys.size());
  for (const auto& m:markers) {
    if (m.ptr<0 || (sign!=0 && sign*m.q<0)) continue;
    const double a=.5*dt*m.q/m.m;
    const auto& trace=mesh.local[1][m.leaf];
    Vector source = response ? Vector{} : m.old;
    if(field) {
      const auto e=P::Gather(m.basis,trace,*field);
      for(int d=0;d<3;++d) source[d]+=a*e[d];
    }
    Vector t=m.b;
    for(double& x:t) x*=a;
    const double scale=m.q*m.w*(fault=="duplicate" && m.q<0 ? 2. : 1.);
    P::Scatter(m.basis,trace,P::Rotate(source,t),scale,global,fault=="drop-fold");
  }
  V::OwnerMass::Sum(global);
  return global;
}

// An affine field's line integral or face flux equals its value at the
// entity midpoint times its oriented length/area. Test every vector
// component and every coordinate, including the negative y-face normal.
void CheckInterpolation(const C::Complex& mesh) {
  for (int degree=1;degree<=2;++degree) {
    // A globally linear Cartesian field is not a function on the torus.
    // Constants and the constrained gradient identity are global tests.
    for(int component=0;component<3;++component) for(int term=-1;term<(periodicCrossing ? 0 : 3);++term) {
      Values field;
      const unsigned mask=degree==1 ? 1u<<component : 7u^(1u<<component);
      for(const auto& key:mesh.degrees[degree].keys) {
        const double h=key.step*C::tick;
        const double point=term<0 ? 1. : C::tick*key.lower[term]+((mask&(1u<<term)) ? h/2 : 0.);
        field.push_back(key.axes==mask ? (degree==2 && component==1 ? -1. : 1.)*
                                             point*(degree==1 ? h : h*h) : 0.);
      }
      for(size_t l=0;l<mesh.leaves.size();++l) {
        const auto& cell=mesh.leaves[l];
        Vector x{};
        for(int d=0;d<3;++d) x[d]=C::tick*(cell.lower[d]+cell.width*(2+d)/8.);
        const auto value=P::Gather(P::VectorBasis(mesh,l,degree,x,false),mesh.local[degree][l],field);
        for(int d=0;d<3;++d)
          Require(std::abs(value[d]-(d==component ? term<0 ? 1. : x[term] : 0.))<=2e-13,
                  "coupled AMR: constant or affine particle field lost at a trace");
      }
    }
  }

  // Differentiate the independently expanded constrained nodal function
  // on every leaf, and compare it with the gather of its discrete edge
  // gradient. The signed differences distinguish curl/work pairing from
  // interpolation accuracy.
  const auto phi=C::Input(mesh.degrees[0]);
  const auto gradient=mesh.Apply(0,phi);
  for(size_t l=0;l<mesh.leaves.size();++l) {
    const auto& cell=mesh.leaves[l];
    Vector r{.125,.375,.625},x{},expected{};
    std::array<std::array<double,3>,3> shape{},derivative{};
    const double h=cell.width*C::tick;
    for(int d=0;d<3;++d) {
      x[d]=cell.lower[d]*C::tick+h*r[d];
      shape[d]=C::Nodal(r[d]);
      derivative[d]={4*r[d]-3,4-8*r[d],4*r[d]-1};
    }
    for(size_t i=0;i<cell.keys[0].size();++i) {
      const auto ix=C::LocalBasisIndex(cell,cell.keys[0][i]);
      const double coefficient=C::Complex::RowValue(mesh.local[0][l][i],phi)/h;
      for(int d=0;d<3;++d) expected[d]+=coefficient*derivative[d][ix[d]]*
        shape[(d+1)%3][ix[(d+1)%3]]*shape[(d+2)%3][ix[(d+2)%3]];
    }
    const auto sampled=P::Gather(P::VectorBasis(mesh,l,1,x,false),mesh.local[1][l],gradient);
    for (int d=0;d<3;++d)
      Require(std::abs(sampled[d]-expected[d])<=2e-13,
              "coupled AMR: pointwise gather-gradient identity failed");
  }
}

void WriteMarkers(FILE* output,const Markers& markers) {
  Values data(markerCount*20);
  for(size_t id=0;id<markerCount;++id) {
    const auto& m=markers[id];
    if(m.ptr<0) continue;
    double* v=data.data()+20*id;
    v[0]=1.;
    v[1]=m.leaf;
    v[2]=PIC::ThisThread;
    v[3]=m.q; v[4]=m.m; v[5]=m.w;
    const Vector* columns[]={&m.x,&m.old,&m.e,&m.b};
    for(int i=0;i<4;++i) std::copy(columns[i]->begin(),columns[i]->end(),v+6+3*i);
  }
  V::OwnerMass::Sum(data);
  V::Write(output,data.data(),data.size());
}

void Run(bool mixed,bool fine) {
  const Settings s=ReadSettings(mixed);
  auto leaves=C::GetLeaves();
  Require(C::CoveredExactly(leaves,mixed,fine),"coupled AMR: wrong allocated geometry");
  C::Complex mesh(std::move(leaves),FieldKeys());
  if (s.fault=="wrong-trace") {
    // Corrupt the same trace seen by both gather and scatter. Their
    // adjoint pairing survives, but affine reproduction must diagnose it.
    bool changed=false;
    for(size_t l=0;l<mesh.leaves.size() && !changed;++l)
      for(size_t i=0;i<mesh.leaves[l].keys[1].size() && !changed;++i)
        if (!mesh.degrees[1].index.count(mesh.Canonical(mesh.leaves[l].keys[1][i]))) {
          mesh.local[1][l][i].front().second*=.5;
          changed=true;
        }
    Require(changed,"coupled AMR: trace fault requires mixed geometry");
  }
  for(int k=0;k<3;++k) Require(mesh.Diagram(k)==0.,"coupled AMR: noncommuting trace");
  for(int k=0;k<2;++k) Require(mesh.Square(k)==0.,"coupled AMR: nonsquare-zero incidence");
  CheckInterpolation(mesh);
  const V::Operator op(mesh);
  InitializeParticles(s);
  const bool vacuum=s.loading=="vacuum";
  const auto choose=Option("AMPS_COUPLED_KRYLOV","60");
  Require(choose=="30" || choose=="60","coupled AMR: invalid Krylov length");
  const int length=choose=="30" ? 30 : 60;
  Values e(mesh.degrees[1].keys.size()),b(mesh.degrees[2].keys.size());
  if(vacuum) {
    auto potential=V::InitialPotential(mesh.degrees[1]);
    if (periodicCrossing) for(std::size_t i=0;i<potential.size();++i) {
      const auto key=mesh.degrees[1].keys[i];
      // A periodic vector potential yields exactly closed magnetic
      // fluxes. Asymmetric wave indices exercise orientation at seams.
      const double k=2*std::acos(-1.)/64.;
      potential[i]=std::sin(k*(2*key.lower[0]+key.lower[1]+key.lower[2]))*key.step/64.;
    }
    b=mesh.Apply(1,potential);
  }
  FILE* data=nullptr;
  if(PIC::ThisThread==0) {
    data=std::fopen("coupled.f64","wbx");
    Require(data!=nullptr,"coupled AMR: cannot open receipt");
    const double head[]={2.,double(e.size()),double(b.size()),double(s.steps),dt,
                         double(PIC::nTotalThreads),double(length),double(mesh.leaves.size())};
    V::Write(data,head,8);
    FILE* layout=std::fopen("coupled-geometry.tsv","wx");
    Require(layout!=nullptr,"coupled AMR: cannot open geometry");
    for(const auto& leaf:mesh.leaves)
      std::fprintf(layout,"%d %d %d %d %d\n",leaf.lower[0],leaf.lower[1],leaf.lower[2],leaf.width,leaf.owner);
    Require(std::fclose(layout)==0,"coupled AMR: incomplete geometry");
  }
  if(data) {
    V::Write(data,e.data(),e.size());
    V::Write(data,b.data(),b.size());
  }
  const double half=.5*dt;
  const double coupling=s.fault=="drop-4pi" ? 1. : fourPi;
  for(int n=0;n<s.steps;++n) {
    auto markers=ReadMarkers(mesh.leaves,vacuum);
    for(auto& m:markers) if(m.ptr>=0) {
      m.basis=P::VectorBasis(mesh,m.leaf,1,m.x,false);
      m.b=P::Gather(P::VectorBasis(mesh,m.leaf,2,m.x,s.fault=="magnetic-y"),mesh.local[2][m.leaf],b);
      m.b[0]+=.5;
    }
    if(n>0 && s.fault=="stale") for(auto& m:markers) m.old={};
    if(s.fault=="reverse-electron") for(auto& m:markers) m.q=std::abs(m.q);
    const auto j0=Current(mesh,markers,nullptr,false,0,s.fault);
    if(n==0) {
      auto probe=C::Input(mesh.degrees[1]);
      for(double& value:probe) value/=64.;
      auto affine=C::Affine(1,mesh.degrees[1]);
      for(const auto* p:{&probe, &affine}) {
        const Values action=s.fault=="drop-k" ? Values(p->size()) :
          Current(mesh,markers,p,true,0,s.fault);
        V::Write(data,p->data(),p->size());
        V::Write(data,action.data(),action.size());
      }
    }
    // The magnetic field contains face fluxes and Faraday uses oriented
    // circulation C e. Contract the old face flux with M_B and scatter
    // by C^T to put the Ampere source in electric dual coordinates.
    // The old E term needs its electric metric for the same reason.
    // j0 is already a dual from the gather transpose. Eliminating
    // B_mid adds half^2 C^T M_B C to the Schur matrix.
    auto rhs=V::Axpy(op.electric.Apply(e),half,mesh.Transpose(1,op.magnetic.Apply(b)));
    rhs=V::Axpy(std::move(rhs),-coupling*half,j0);
    const auto apply=[&](const Values& trial) {
      auto value=op.Schur(trial,half);
      if(!vacuum && s.fault!="drop-k")
        value=V::Axpy(std::move(value),coupling*half,Current(mesh,markers,&trial,true,0,s.fault));
      return value;
    };
    auto solve=Solve(apply,rhs,e,op.electric.diagonal,length,s.budget,
                     periodicCrossing && vacuum ? 4e-15 : tolerance);
    const auto& mid=solve.midpoint;
    const auto currentE=Current(mesh,markers,&mid,false,-1,s.fault);
    const auto currentI=Current(mesh,markers,&mid,false,1,s.fault);
    // Updating with the same incidence preserves D B whenever D C=0.
    // The full electric step reflects the old endpoint through E_mid.
    // The mover consumes E_mid and old B at the position used to build K.
    auto afterB=V::Axpy(b,-dt,mesh.Apply(1,mid));
    auto afterE=V::Axpy(C::Diff(mid,e),1.,mid);
    for(auto& m:markers) if(m.ptr>=0)
      m.e=P::Gather(m.basis,mesh.local[1][m.leaf],s.fault=="old-electric" ? e : mid);

    PushSampled(markers,s.fault=="drop-wrap");
    const auto after=ReadMarkers(mesh.leaves,vacuum);

    const double info[]={double(n),solve.residual,double(solve.iterations)};
    V::Write(data,info,3);
    if(data) for(const auto* v:{&j0,&currentE,&currentI,&mid,
                                static_cast<const Values*>(&afterE),static_cast<const Values*>(&afterB)})
      V::Write(data,v->data(),v->size());
    WriteMarkers(data,markers);
    WriteMarkers(data,after);
    e=std::move(afterE);
    b=std::move(afterB);
  }
  if(data) Require(std::fclose(data)==0,"coupled AMR: incomplete field history");
  if(PIC::ThisThread==0) std::printf("FO_AMR_COUPLED_V1 steps=%d leaves=%zu\n",s.steps,mesh.leaves.size());
}
} // namespace LinkedCochainCrossing
