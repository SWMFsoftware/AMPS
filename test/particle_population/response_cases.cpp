// Numerical acceptance and sensitivity tests for the bounded operator
// observer. The stand-alone variant uses the same projection and scoring
// code as the field solver. The linked MPI variant supplies analytical
// leaf tensors to the actual sparse native assembler, including remote
// ownership of masters at a 2:1 interface.
#ifdef AMPS_POPULATION_RESPONSE_MPI
#include "pic.h"
#include "ecsim/native_amr_operator.h"
#else
#include "ecsim/composite_nodal.h"
#endif
#include "particle_population/population_response.h"
#include <iostream>
#include <numeric>

namespace A=PIC::ParticlePopulation::Response;
namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
using A::Triple;
using A::Real;
using A::Require;

namespace {
void Near(Real actual,Real expected,const char* message) {
  Require(std::abs(actual-expected)<=256*std::numeric_limits<double>::epsilon()*
          std::max(1.L,std::abs(expected)),message);
}

// Recover the three *uneliminated* rows of the equations. An incorrect
// Hall sign would leave the energy-like scalar v . (v cross B) blind.
void Rotation() {
  for(const Triple f: {Triple{0,0,0},Triple{1,-2,3},Triple{.25L,0,1}}) {
    for(const Triple t:{Triple{},Triple{0,0,1},Triple{2,-1,3},Triple{-1,.375L,7}}) {
      auto x=A::Invert(f,t);
      for(int d=0;d<3;++d)
        Near(x[d]-x[(d+1)%3]*t[(d+2)%3]+x[(d+2)%3]*t[(d+1)%3],f[d],
             "implicit Lorentz row");
    }
  }
  Require(A::Invert({1,0,0},{0,0,1})==Triple{.5L,-.5L,0},"ion Hall orientation");
  Require(A::Invert({1,0,0},{0,0,-1})==Triple{.5L,.5L,0},"electron Hall orientation");
}

void Motional() {
  // A two-master hanging edge has Bz=(1,3) and Ux=(0,2). Its normal
  // motional y field is (0+6)/2, different from (0+2)(1+3)/4.
  N::Row trace{{0,.5},{1,.5}};
  N::Values b{0,0,1,0,0,3},u{0,0,0,2,0,0},e{1,1,-1,0,0,1};
  std::array<N::Values,A::probeCount> tests{e,e,e};
  auto standard=A::Project(trace,b,&u,e,tests,nullptr);
  Require(standard.motional==Triple{0,3,0},"order of motional projection");
  Require(A::Motional(standard.drift,standard.b)==Triple{0,2,0},"nonzero interpolation control");
  N::Vector local{0,0,4};
  auto overridden=A::Project(trace,b,&u,e,tests,&local);
  Require(overridden.motional==Triple{0,4,0},"wrong side magnetic field");
  // Uniform drift and guide field give R(U + a E_u)=U. A particle
  // on the drift then has exactly zero source in the comoving frame,
  // while a full signed current crosses a physical test surface.
  A::Chart chart{};
  chart.fill(overridden);
  const Triple lift{-.5L,3.5L,0}; // add H delta E=(.5,.5,0)
  for(int sign:{-1,1}) {
    A::Corners corners{};
    A::Actions response{};
    auto sample=A::Accumulate(chart,A::Weights({.5L,.25L,.75L}),{1,0,0},lift,
                              2*sign,.25L*sign,corners,response);
    Require(sample.laboratory==Triple{1,0,0} && sample.laboratory==sample.gap,"uniform drift identity");
    Triple sum{};
    for(const auto& c:corners) A::Add(sum,1,c.lab);
    Near(sum[0],2*sign,"lost signed bulk current");
  }
}

void Disturbance() {
  // The original group comprises six unit-speed markers in axial pairs,
  // four stationary survivors and six additional +/-x markers. Remove
  // those last six and double the moving survivors. With B=0, qw=w,
  // a=1 the response quadratic form is sum w (H z)^2 for the test
  // vector z whose x component alternates along y. The five invariants
  // match exactly yet 6 * (1-2*0.1)^2 = 3.84 is completely lost.
  A::Chart chart{};
  for(unsigned c=0;c<8;++c) {
    chart[c].test[2]={c&2 ? -1.L : 1.L,0,0};
    chart[c].testGross[2]=1;
  }
  auto deposit=[&](bool after,bool rebuildFlow) {
    A::Actions response{};
    A::Corners source{};
    Triple second{},p{};
    Real mass=0;
    for(unsigned m=0;m<(after ? 10u : 16u);++m) {
      const Real w=after && m<6 ? 2 : 1;
      const Real y=m<10 ? .5L : .1L;
      Triple v{};
      if(m<6 || m>=10) v[m<6 ? m/2 : 0]=(m&1) ? -1 : 1;
      // A nonzero fixed background contribution is supplied by the rest
      // of this manufactured plasma. Refresh mass-weighted drift after
      // redistribution. B=0 removes magnetic and interpolation ambiguity.
      for(unsigned c=0;c<8;++c) {
        const Real groupMass=after ? 8 : 5+6*(c&2 ? .1L : .9L);
        const Real referenceMass=5+6*(c&2 ? .1L : .9L);
        chart[c].drift={1/(1+(rebuildFlow ? groupMass : referenceMass)),0,0};
        chart[c].driftGross=chart[c].drift[0];
      }
      A::Accumulate(chart,A::Weights({.5L,y,.5L}),v,{},w,1,source,response);
      mass+=w;
      A::Add(p,w,v);
      for(unsigned d=0;d<3;++d) second[d]+=w*v[d]*v[d];
    }
    Require(mass==16 && p==Triple{} && second==(after ? Triple{4,4,4} : Triple{8,2,2}),
            "moment or pressure sensitivity");
    Real quadratic=0,gap=0;
    for(unsigned i=0;i<8;++i) {
      quadratic+=chart[i].test[2][0]*response[i].value[2][0];
      gap+=source[i].gap[0];
    }
    Near(quadratic,after ? 0.L : 3.84L,"alternating action not distinguished");
    return gap;
  };
  const auto original=deposit(false,false);
  const auto frozen=deposit(true,false);
  const auto refreshed=deposit(true,true);
  Near(refreshed,16.L/9,"recomputed drift");
  Require(std::abs(original-frozen)>.01L && std::abs(refreshed-frozen)>.01L,
          "frozen versus recomputed drift indistinguishable");
}

void Clocks() {
  auto rejected=[](auto f) {
    try {f();} catch(const std::runtime_error&) {return true;}
    return false;
  };
  A::ClockCheck c;
  c.Prepare(1);
  Require(rejected([&]{c.Prepare(1);}),"duplicate preparation accepted");
  c.Solve(1);
  Require(rejected([&]{c.Solve(2);}),"stale generation accepted");
  c.Prepare(2);
  Require(rejected([&]{c.Solve(1);}),"repeated solve accepted");
  c.Solve(2);
  A::CommittedClock committed;
  Require(rejected([&]{committed.Prepare(1,1);}),"wrong launch generation accepted");
  committed.Prepare(1,0);
  committed.Solve(1,0);
  Require(rejected([&]{committed.Prepare(2,0);}),"missed transaction accepted at deposit");
  committed.Prepare(2,1);
  Require(rejected([&]{committed.Solve(2,2);}),"stale native sample generation accepted at solve");
  committed.Solve(2,1);
  committed.Prepare(3,2);
  Require(committed.clock.solved==2 && committed.generation==2,"look-ahead invented a solve");
  A::Error error;
  error.Compare(0,0,0);
  Require(error.Pass(),"quiet rank refused");
  error.Compare(1.e-90L,0,0);
  Require(!error.Pass(),"zero-scale signal ignored");
  Require(rejected([&]{error.Compare(std::numeric_limits<Real>::quiet_NaN(),0,1);}),
          "NaN escaped");
}

struct Interface {
  // Seven unrefined cells of width two and eight children of the lower
  // octant. Leaf 1 at (1,0,0) touches the coarse x face. Its corner 7 is
  // a face-interior hanging point shared by four independent masters.
  static std::vector<N::Leaf> Make() {
    std::vector<N::Leaf> leaves;
    for(int h:{1,2}) for(int i=(h==1 ? 0 : 1);i<8;++i)
      leaves.push_back({{h*(i&1),h*((i>>1)&1),h*((i>>2)&1)},h});
    return leaves;
  }
  std::vector<N::Leaf> leaves=Make();
  N::Operator mesh{leaves,1.,2};
  const std::size_t leaf=1;
  std::array<N::Values,A::probeCount> tests;
  A::Chart chart{};
  Interface() {
    std::vector<std::size_t> free(mesh.volume.size());
    std::iota(free.begin(),free.end(),0);
    tests=A::Probes(mesh.nodes,free,4);
    N::Values b(free.size()),u(free.size()),e(free.size());
    for(std::size_t i=2;i<b.size();i+=3) b[i]=4.;
    const auto& trace=mesh.CornerTrace(leaf);
    Require(trace[7].size()==4,"wrong hanging face");
    for(unsigned i=0;i<8;++i) {
      chart[i]=A::Project(trace[i],b,&u,e,tests,nullptr);
      auto x=N::Corner(leaves[leaf],i);
      for(int d=0;d<3;++d) {
        Near(chart[i].test[0][d],d==1 ? -2. : d+1.,"constant shape");
        Near(chart[i].test[1][d],(x[d]+.5*x[(d+1)%3]-.25*x[(d+2)%3])/4.-.25,"affine shape");
      }
    }
  }
};

#ifdef AMPS_POPULATION_RESPONSE_MPI
void Sparse(const Interface& geometry) {
  namespace Native=PIC::FieldSolver::Electromagnetic::ECSIM::NativeAMR;
  const auto& mesh=geometry.mesh;
  const auto& trace=mesh.CornerTrace(geometry.leaf);
  // Distribute by leaf, so that the active cell has off-rank master
  // assembly at four ranks. Each rank holds the analytical oracle but
  // only the particle owner supplies the active tensor to Assemble.
  std::vector<int> owner;
  std::vector<std::size_t> local;
  for(std::size_t i=0;i<geometry.leaves.size();++i) {
    owner.push_back(int(i%PIC::nTotalThreads));
    if(owner.back()==PIC::ThisThread) local.push_back(i);
  }
  const double half=.25;
  const double factor=4.*std::acos(-1.)*half;
  Native::ElectricRows rows(mesh,owner,std::vector<bool>(mesh.nodes.size(),true),local,half);
  struct Cell {std::array<std::array<N::Vector,3>,36> response{};};
  auto make=[&](bool split) {
    std::vector<Cell> cells(local.size());
    for(std::size_t l=0;l<local.size();++l) if(local[l]==geometry.leaf)
      for(double y:split ? std::vector<double>{.25,.75} : std::vector<double>{.5}) {
        // q=m=1, Bz=4, a=1/4, t_z=1. R_x=(.5,-.5,0) for
        // an x-directed input, R_y=(.5,.5,0), R_z=(0,0,1).
        const N::Vector position{.375,y,.625};
        for(unsigned i=0;i<8;++i) for(unsigned j=0;j<=i;++j) {
          auto& block=cells[l].response[i*(i+1)/2+j];
          const auto c=(split ? 1. : 2.)*half*N::CIC(position,i)*N::CIC(position,j);
          block[0][0]+=.5*c; block[0][1]-=.5*c;
          block[1][0]+=.5*c; block[1][1]+=.5*c;
          block[2][2]+=c;
        }
      }
    return cells;
  };
  A::Actions post{};
  A::Corners source{};
  for(Real y:{.25L,.75L})
    A::Accumulate(geometry.chart,A::Weights({.375L,y,.625L}),{}, {},1,half,source,post);
  // Both matrices describe valid configurations. The bad case has the
  // exact same charge and first spatial moment, but still represents
  // the old unsplit pair products. A current-only residual can miss it.
  std::array<double,2> worst{};
  for(int active=0;active<2;++active) {
    rows.Assemble(make(active!=0),factor);
    A::Error error;
    for(unsigned l=0;l<A::probeCount;++l) {
      const auto& u=geometry.tests[l];
      const int actions=rows.Actions();
      const auto observed=rows.Multiply(rows.Restrict(u,1),false);
      Require(rows.Actions()==actions,"development probe counted as a solve action");
      const auto magnetic=mesh.CurlTranspose(mesh.Curl(u));
      const auto magneticGross=A::CurlGross(mesh,geometry.leaves.size(),u);
      std::vector<Real> k(u.size()),gross(u.size());
      for(unsigned c=0;c<8;++c) for(auto [m,w]:trace[c]) for(int d=0;d<3;++d) {
        k[3*m+d]+=w*post[c].value[l][d];
        gross[3*m+d]+=w*post[c].gross[l];
      }
      for(std::size_t d=0;d<observed.size();++d) {
        const auto m=rows.OwnedRows()[d/3];
        const auto i=3*m+d%3;
        const auto v=mesh.volume[i]*u[i],curl=half*half*magnetic[i];
        error.Compare(observed[d]*rows.SqrtVolume()[m],v+curl+factor*k[i],
                      std::abs(v)+half*half*magneticGross[i]+factor*gross[i]);
      }
    }
    worst[active]=double(error.worst);
  }
  MPI_Allreduce(MPI_IN_PLACE,worst.data(),2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread)
    std::cout<<"native post_split_defect="<<worst[1]<<" stale_defect="<<worst[0]<<std::endl;
  Require(worst[1]<=A::tolerance,"correct assembly missed");
  Require(worst[0]>A::tolerance,"stale assembly undetected");
}
#endif
}

int main() {
#ifdef AMPS_POPULATION_RESPONSE_MPI
  PIC::InitMPI();
#endif
  Rotation();
  Motional();
  Clocks();
  Disturbance();
  Interface patch;
#ifdef AMPS_POPULATION_RESPONSE_MPI
  Sparse(patch);
  if(!PIC::ThisThread)
    std::cout<<"PASS native stale and refreshed response, MPI ranks="<<PIC::nTotalThreads<<std::endl;
  MPI_Finalize();
#else
  std::cout<<"PASS rotation, motional, clock, disturbance, AMR trace"<<std::endl;
#endif
}
