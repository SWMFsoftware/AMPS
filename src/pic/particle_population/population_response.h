#pragma once

// Development observer for the *existing* bounded full-orbit deposition.
// Nothing here changes a velocity, a particle weight, the field RHS or the
// decision to move a particle.  The normal solver has a zero observation
// window.  Enable must be called collectively before the first preparation.
// The math is usable without MPI or the particle buffer so that analytical
// controls can exercise exactly the code used to score a linked deposit.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace PIC::ParticlePopulation::Response {
using Clock=unsigned long long;
using Real=long double;
using Triple=std::array<Real,3>;
using Shape=std::array<Real,8>;
inline constexpr Real tolerance=2.e-11L;
inline constexpr unsigned probeCount=3;
inline Clock firstState=0,lastStep=0;

inline void Enable(Clock steps,Clock start=0) {
  // A repeated registration could otherwise silently change the window
  // or truncate the trace after the first call to the field solver.
  if(steps<=start || lastStep) throw std::invalid_argument("population response: invalid observation window");
  firstState=start;
  lastStep=steps;
}
inline bool Active(Clock step) {return step>firstState && step<=lastStep;}
inline Clock ObservationStep(Clock physical) {return physical-firstState;}

inline void Require(bool pass,const char* why) {
  if(!pass) throw std::runtime_error(why);
}

// The preparation for push k sees the completed (k-1) particle generation.
// Native prepares that generation in Task 8 of the preceding push, whereas
// composite nodal normally prepares it on entry to the next solve.  The last
// native look-ahead has no corresponding solve and must not invent an event.
struct ClockCheck {
  Clock prepared=0,solved=0;
  void Prepare(Clock push) {
    Require(push==solved+1 && prepared==solved,"population response: stale or duplicate preparation");
    prepared=push;
  }
  void Solve(Clock push) {
    Require(push==prepared && push==solved+1,"population response: stale sample generation");
    solved=push;
  }
};

// Bind preparation and consumption to the actual AfterExchange sequence,
// independently of the push counter. A native look-ahead is allowed to
// remain prepared after the last solve.
struct CommittedClock {
  ClockCheck clock;
  Clock generation=0;
  void Prepare(Clock push,Clock committed) {
    Require(push>0 && committed==push-1,"population response: wrong committed generation at deposit");
    clock.Prepare(push);
    generation=committed;
  }
  void Solve(Clock push,Clock committed) {
    Require(committed==generation,"population response: wrong committed generation at solve");
    clock.Solve(push);
  }
};

inline Real Norm1(const Triple& a) {
  return std::abs(a[0])+std::abs(a[1])+std::abs(a[2]);
}
inline void Add(Triple& target,Real factor,const Triple& value) {
  for(unsigned d=0;d<3;++d) target[d]+=factor*value[d];
}
inline Triple Scale(Real factor,Triple v) {
  for(auto& x:v) x*=factor;
  return v;
}
inline Triple Motional(const Triple& u,const Triple& b) {
  // B cross U = -U cross B in the solver's c=1 Gaussian NORM frame.
  return {b[1]*u[2]-b[2]*u[1],b[2]*u[0]-b[0]*u[2],b[0]*u[1]-b[1]*u[0]};
}

// Solve (I - a (. cross B_old)) v = f.  Use direct Gaussian elimination
// rather than the production formula involving f cross t and t dot f.
// The leading principal minors are 1, 1+t_z^2 and 1+|t|^2, so there is no
// zero pivot for finite magnetic fields of either sign.  The denominator
// cannot be replaced by a scalar damping factor: the parallel component
// is unchanged and the other components rotate as well as change length.
inline Triple Invert(const Triple& f,const Triple& t) {
  const Real x=t[0],y=t[1],z=t[2];
  // Eliminate v_x from v_x - z v_y + y v_z = f_x.
  const Real a=1+z*z,b=-x-z*y,c=x-y*z,d=1+y*y;
  const Real r=f[1]-z*f[0],s=f[2]+y*f[0];
  const Real vz=(s-c*r/a)/(d-c*b/a);
  const Real vy=(r-b*vz)/a;
  return {f[0]+z*vy-y*vz,vy,vz};
}

inline Shape Weights(const Triple& fraction) {
  Shape shape{};
  for(unsigned i=0;i<8;++i) {
    shape[i]=1;
    for(unsigned d=0;d<3;++d) {
      const Real u=fraction[d];
      Require(u>=-1.e-12L && u<=1+1.e-12L,"population response: bad owner coordinate");
      shape[i]*=(i&(1u<<d)) ? u : 1-u;
    }
  }
  return shape;
}

// Vertex data are TOTAL old B, the flow U, its motional electric field,
// and the perturbation of midpoint E.  The constant E lift is added once
// after interpolation.  Each diagnostic probe is defined on independent
// physical masters.  A parity wave assigned separately to hanging vertices
// would test a different electric space from the one used by GMRES.
struct Vertex {
  Triple b{},drift{},motional{},mid{};
  std::array<Triple,probeCount> test{};
  Real bGross=0,driftGross=0,motionalGross=0,midGross=0;
  std::array<Real,probeCount> testGross{};
};
using Chart=std::array<Vertex,8>;

template<class Array>
inline Triple Read(const Array& a,std::size_t master) {
  return {Real(a.at(3*master)),Real(a.at(3*master+1)),Real(a.at(3*master+2))};
}

template<class Row,class Array>
inline Vertex Project(const Row& row,const Array& oldB,const Array* flow,
                      const Array& perturbation,const std::array<Array,probeCount>& tests,
                      const std::array<double,3>* localB) {
  Vertex result;
  Real sum=0;
  for(const auto& entry:row) {
    const auto m=entry.first;
    const Real w=entry.second;
    sum+=w;
    auto accumulate=[&](Triple& target,Real& gross,const Triple& source) {
      Add(target,w,source);
      gross+=std::abs(w)*Norm1(source);
    };
    const auto b=Read(oldB,m);
    accumulate(result.b,result.bGross,b);
    accumulate(result.mid,result.midGross,Read(perturbation,m));
    if(flow) {
      const auto u=Read(*flow,m);
      accumulate(result.drift,result.driftGross,u);
      // With the normal nodal gather U x B lives at independent masters.
      // Interpolate that product through the actual prolongation P.  Keep
      // a pre-cancellation scale even for a velocity almost parallel to B.
      Add(result.motional,w,Motional(u,b));
      result.motionalGross+=std::abs(w)*Norm1(u)*Norm1(b);
    }
    for(unsigned l=0;l<probeCount;++l)
      accumulate(result.test[l],result.testGross[l],Read(tests[l],m));
  }
  Require(std::abs(sum-1)<=64*std::numeric_limits<double>::epsilon(),
          "population response: invalid hanging trace");
  if(localB) {
    // Coarse and fine leaves can sample different values at this point.
    // Reconstruct the motional field on THIS side of the interface,
    // before doing the particle gather, including the background once.
    result.b={(*localB)[0],(*localB)[1],(*localB)[2]};
    result.bGross=Norm1(result.b);
    result.motional=Motional(result.drift,result.b);
    result.motionalGross=result.driftGross*result.bGross;
  }
  return result;
}

template<class Nodes>
inline std::array<std::vector<double>,probeCount> Probes(
    const Nodes& nodes,const std::vector<std::size_t>& freeDofs,int ticks) {
  // Characteristic walls remain free. A pinned-wall problem must restrict
  // the test vectors to the same perturbation space as the solver.
  Require(ticks>0,"population response: invalid mesh size");
  std::array<std::vector<double>,probeCount> t;
  for(auto& column:t) column.resize(3*nodes.size());
  for(auto i:freeDofs) {
    const auto& x=nodes.at(i/3);
    const unsigned d=i%3;
    t[0][i]=d==1 ? -2. : d+1.;
    t[1][i]=(x[d]+.5*x[(d+1)%3]-.25*x[(d+2)%3])/ticks-.25;
    // Activate both the fine-grid and the coarse-grid Nyquist patterns.
    // Using fine tick parity alone makes the coarse grid see a constant.
    const int parity=(x[d]&1) ^ ((x[(d+1)%3]/2)&1);
    t[2][i]=parity ? -1. : 1.;
  }
  return t;
}

struct Sample {
  Triple b{},drift{},motional{},electric{},laboratory{},gap{};
  Real bGross=0,driftGross=0,motionalGross=0,electricGross=0;
};
struct Moment {
  // Integrated signed current in solver units. No division by cell volume,
  // no master transpose and no multiplication by dt in the file. The weak
  // continuity observer applies its own shape derivatives and clock.
  Triple lab{},gap{};
  Real charge=0,gross=0;
};
using Corners=std::array<Moment,8>;
struct Action {
  std::array<Triple,probeCount> value{};
  std::array<Real,probeCount> gross{};
};
using Actions=std::array<Action,8>;

inline Sample Accumulate(const Chart& corner,const Shape& h,const Triple& v,
                         const Triple& lift,Real qw,Real a,Corners& moments,Actions& action) {
  Sample s;
  s.electric=lift;
  s.electricGross=Norm1(lift);
  std::array<Triple,probeCount> field{};
  std::array<Real,probeCount> appliedGross{};
  for(unsigned k=0;k<8;++k) {
    const auto& c=corner[k];
    Add(s.b,h[k],c.b);
    Add(s.electric,h[k],c.mid);
    Add(s.drift,h[k],c.drift);
    Add(s.motional,h[k],c.motional);
    s.bGross+=std::abs(h[k])*c.bGross;
    s.electricGross+=std::abs(h[k])*c.midGross;
    s.driftGross+=std::abs(h[k])*c.driftGross;
    s.motionalGross+=std::abs(h[k])*c.motionalGross;
    for(unsigned l=0;l<probeCount;++l) {
      Add(field[l],h[k],c.test[l]);
      appliedGross[l]+=std::abs(h[k])*c.testGross[l];
    }
  }
  // Particle velocities and current are in the laboratory frame.
  // Maxwell uses J_lab - J_gap for the relative-current formulation.
  // In laboratory mode both drift inputs are exactly zero. In particular
  // subtracting U from a diagnostic velocity after the Lorentz solve
  // would miss the rotation of the motional part at a nonuniform field.
  const auto t=Scale(a,s.b);
  auto f=v,g=s.drift;
  Add(f,a,s.electric);
  Add(g,a,s.motional);
  s.laboratory=Invert(f,t);
  s.gap=Invert(g,t);
  const Real gross=Norm1(v)+s.driftGross+std::abs(a)*(s.electricGross+s.motionalGross);
  // Apply K directly as a sum over particles. This avoids all of the
  // production 36-pair tensor indexing, symmetry and cache reuse.
  for(auto& probe:field) probe=Scale(a,Invert(probe,t));
  for(unsigned i=0;i<8;++i) {
    const Real z=h[i]*qw;
    auto& j=moments[i];
    Add(j.lab,z,s.laboratory);
    Add(j.gap,z,s.gap);
    j.charge+=z;
    j.gross+=std::abs(z)*gross;
    for(unsigned l=0;l<probeCount;++l) {
      Add(action[i].value[l],z,field[l]);
      action[i].gross[l]+=std::abs(a*z)*appliedGross[l];
    }
  }
  return s;
}

// Componentwise errors are normalized by the gross input contributions
// to this vector row, before alternating fields, comoving subtraction
// or electron/proton cancellation. A vanishing row has no arbitrary
// absolute floor. NaNs must fail explicitly, including on empty ranks.
struct Error {
  Real worst=0;
  std::size_t comparisons=0;
  void Compare(Real value,Real expected,Real gross) {
    Require(std::isfinite(value) && std::isfinite(expected) && std::isfinite(gross) && gross>=0,
            "population response: nonfinite comparison");
    const Real diff=std::abs(value-expected);
    worst=std::max(worst,gross>0 ? diff/gross : (diff ? std::numeric_limits<Real>::infinity() : 0));
    ++comparisons;
  }
  template<class Array>
  void Vector(const Array& observed,const Triple& expected,Real gross) {
    for(unsigned d=0;d<3;++d) Compare(observed[d],expected[d],gross);
  }
  bool Pass() const {return worst<=tolerance;}
};

// The assembled operator contains s^2 L^T V L. Even if a component
// of L u vanishes exactly, each nonzero term in the double product
// contributes to rounding of a CSR multiply. Use |L|^T V |L| |u|
// as that row's gross curl contribution, taking magnitudes BEFORE
// cancellation. This leaves the separate plasma-only gate untouched.
template<class Mesh,class Array>
inline std::vector<Real> CurlGross(const Mesh& mesh,std::size_t ncell,const Array& u) {
  std::vector<Real> gross(u.size());
  for(std::size_t l=0;l<ncell;++l) for(const auto& row:mesh.CurlRows(l)) {
    Real local=0;
    for(auto [i,a]:row) local+=std::abs(Real(a)*u[i]);
    for(auto [i,a]:row) gross[i]+=std::abs(Real(a))*mesh.CellVolume(l)*local;
  }
  return gross;
}

// All output is indexed by physical owner rank. Only the initiating
// thread writes, after the threaded gather has joined. Save long-double
// moments reversibly for the independent charge ledger. Clock one
// replaces only the current application's trace in its own run directory.
inline void Open(std::ofstream& stream,const char* name,int rank,Clock step,const char* header) {
  const auto file=std::string("population_")+name+"_v1-r"+std::to_string(rank)+".tsv";
  stream.open(file,step==1 ? std::ios::out : std::ios::app);
  Require(stream.is_open(),"population response: output unavailable");
  stream<<std::setprecision(std::numeric_limits<Real>::max_digits10);
  if(step==1) stream<<header<<'\n';
}
inline void Close(std::ofstream& stream) {
  stream.close();
  Require(bool(stream),"population response: incomplete record");
}
inline void Write(std::ofstream& stream,const Triple& v) {
  for(auto x:v) stream<<'\t'<<x;
}
} // namespace PIC::ParticlePopulation::Response
