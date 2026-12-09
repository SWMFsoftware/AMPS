#pragma once

#include "periodic_field_keys.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace LinkedCochainAMR {

// An electric cochain represents line integrals of E on oriented edges.
// A magnetic cochain represents fluxes of B through oriented faces. The
// scalar cochains at degree zero and three store vertex values and volume
// integrals. On one AMPS cubic leaf we choose three vertex nodes per axis
// and two oriented half intervals. The tensor-product space uses a nodal
// factor along an inactive axis and an integral factor along an active
// axis. Taking a derivative turns one nodal factor into the difference of
// its endpoint degrees. In these integral coordinates the curl and
// divergence contain incidence signs alone. Cell widths enter the metric
// and the physical field reconstruction.

// The initial fixed-mesh fixtures encode dyadic physical coordinates
// on quarter-cell ticks. The same ticks resolve all of their half edges.
inline constexpr double tick=.25;
using Index=std::array<int,3>;

struct Entity {
  // A bit marks each axis spanned by this degree. Edges run in the
  // positive coordinate direction. A face has the ascending order of its
  // marked axes, so an x-z face has normal -y. The lower point and step
  // locate the full segment or patch even if it ends at a periodic seam.
  unsigned axes;
  Index lower;
  int step;
  bool operator==(const Entity& b) const {
    return axes==b.axes && lower==b.lower && step==b.step;
  }
  bool operator<(const Entity& b) const {
    return std::tie(axes,lower,step)<std::tie(b.axes,b.lower,b.step);
  }
};

struct Leaf {
  Index lower;
  int width;
  int owner;
  std::array<std::vector<Entity>,4> keys;
};

using Row=std::map<Entity,double>;
using Values=std::vector<double>;
using SparseRow=std::vector<std::pair<int,double>>;

inline void Require(bool ok,const char* message) {
  if(!ok) exit(__LINE__,__FILE__,message);
}

inline int Degree(unsigned axes) {
  return bool(axes&1)+bool(axes&2)+bool(axes&4);
}

inline std::array<std::vector<Entity>,4> Elements(const Index& lower,int width) {
  // Each active axis has two choices of half interval. An inactive axis
  // has three choices of node. This gives 27 vertices, 54 edges, 36 faces
  // and 8 volume degrees per leaf before sharing and coarse constraints.
  std::array<std::vector<Entity>,4> keys;
  const int step=width/2;
  for(unsigned axes=0;axes<8;++axes) {
    for(int i=0;i<3-int(bool(axes&1));++i)
      for(int j=0;j<3-int(bool(axes&2));++j)
        for(int k=0;k<3-int(bool(axes&4));++k) {
          keys[Degree(axes)].push_back({axes,{lower[0]+i*step,lower[1]+j*step,lower[2]+k*step},axes ? step : 0});
        }
  }
  return keys;
}

inline bool CoarseTouches(const Entity& key,const Leaf& leaf) {
  bool trace=false;
  for(int d=0;d<3;++d) {
    const int lo=leaf.lower[d],hi=lo+leaf.width,p=key.lower[d];
    const bool tangent=key.axes&(1u<<d);
    if(p<lo || p+(tangent ? key.step : 0)>hi) return false;
    trace|=!tangent && (p==lo || p==hi);
  }
  return trace;
}

inline std::array<double,3> Nodal(double t) {
  // Lagrange polynomials on the reference coordinate t in [0,1].
  // Evaluating at 0, 1/2 or 1 selects the corresponding scalar degree.
  // Their derivatives, written in the integral basis
  // psi_0=3-4t and psi_1=4t-1, yield
  // d/dt [sum_i phi_i u_i] = psi_0(u_1-u_0)+psi_1(u_2-u_1).
  return {2*(t-.5)*(t-1),4*t*(1-t),2*t*(t-.5)};
}

inline Row Restrict(const Entity& key,const Leaf& leaf) {
  // The quadratic nodal polynomials have nodes at 0, 1/2 and 1.
  // The two linear integral basis functions have primitives 3t-2t²
  // and 2t²-t. Multiplying their oriented interval integrals by the
  // transverse point weights gives the actual tensor restriction.
  // For degree k the restriction integrates the coarse interpolant over
  // a fine k-dimensional entity and evaluates the inactive coordinates.
  // Applying a discrete boundary after this restriction must equal
  // restricting its boundary on the coarse trace. This is the discrete
  // form of applying Stokes' theorem to two parts of the same face.
  std::array<std::array<double,3>,3> factor;
  for(int d=0;d<3;++d) {
    const double a=double(key.lower[d]-leaf.lower[d])/leaf.width,b=a+double(key.step)/leaf.width;
    factor[d]=key.axes&(1u<<d) ?
        std::array<double,3>{(b-a)*(3-2*(a+b)),(b-a)*(2*(a+b)-1),0.} : Nodal(a);
  }
  Row rule;
  for(const Entity& source:leaf.keys[Degree(key.axes)]) {
    if(source.axes!=key.axes) continue;
    double value=1.;
    for(int d=0;d<3;++d) value*=factor[d][2*(source.lower[d]-leaf.lower[d])/leaf.width];
    if(value!=0.) rule.emplace(source,value);
  }
  return rule;
}

inline void Add(Row& row,const Entity& key,double value) {
  if(value==0.) return;
  const auto [entry,inserted]=row.try_emplace(key,value);
  if(!inserted && (entry->second+=value)==0.) row.erase(entry);
}

template<class Entry>
inline void Boundary(const Entity& key,Entry entry) {
  // Ascending coordinate orientation fixes the low and high signs:
  // d integral = sum_j (-1)^j [upper_trace_j - lower_trace_j].
  double sign=1.;
  for(int d=0;d<3;++d) {
    if(!(key.axes&(1u<<d))) continue;
    const unsigned boundaryAxes=key.axes^(1u<<d);
    Entity face{boundaryAxes,key.lower,boundaryAxes ? key.step : 0};
    entry(face,-sign);
    face.lower[d]+=key.step;
    entry(face,sign);
    sign=-sign;
  }
}

inline void Accumulate(Row& row,const Row& source,double weight) {
  for(const auto& item:source) Add(row,item.first,weight*item.second);
}

inline double MaxEntry(const Row& row) {
  double norm=0;
  for(const auto& item:row) norm=std::max(norm,std::abs(item.second));
  return norm;
}

struct DegreeMap {
  // The trace stores rows of the local expansion from independent degrees.
  // An identity row is an independent master. The same row appears in
  // the particle gather and in its transpose during scatter. Canonical
  // indices depend on physical keys, so a change in MPI ownership keeps
  // the field meaning and ordering.
  std::map<Entity,Row> trace;
  std::map<Entity,int> index;
  std::vector<Entity> keys;
  std::vector<int> representativeOwner;
};

inline double TensorMassEntry(unsigned axes,const Index& i,const Index& j,double scale) {
  // Exact integrals of products of the nodal quadratic and the
  // unit-half-interval integral bases on the unit reference leaf.
  constexpr double q[3][3]={{4./30,2./30,-1./30},{2./30,16./30,2./30},{-1./30,2./30,4./30}};
  constexpr double w[2][2]={{7./3,-1./3},{-1./3,7./3}};
  for(int d=0;d<3;++d)
    scale*=axes&(1u<<d) ? w[i[d]][j[d]] : q[i[d]][j[d]];
  return scale;
}

inline Index LocalBasisIndex(const Leaf& leaf,const Entity& entity) {
  Index index{};
  for(int d=0;d<3;++d) index[d]=2*(entity.lower[d]-leaf.lower[d])/leaf.width;
  return index;
}

struct Complex {
  // Length of one integer topology tick in physical code units.
  // The incidence and hanging constraints are dimensionless. The metric
  // and gathers use this scale to convert line integrals and face fluxes.
  const double physicalTick;
  std::vector<Leaf> leaves;
  std::array<DegreeMap,4> degrees;
  std::array<std::map<Entity,Row>,3> derivative;
  std::array<std::vector<SparseRow>,3> global;
  std::array<std::vector<std::vector<SparseRow>>,4> local;
  std::array<int,4> hanging{},sharedRanks{};
  PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicFieldKeys periodicKeys;

  Entity Canonical(Entity key) const {
    key.lower=periodicKeys.Canonical(key.lower);
    return key;
  }

  explicit Complex(std::vector<Leaf> input,
      const PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicFieldKeys& keys={},double spacingPerTick=tick)
      :physicalTick(spacingPerTick),leaves(std::move(input)),periodicKeys(keys) {
    for(Leaf& leaf:leaves) leaf.keys=Elements(leaf.lower,leaf.width);
    std::map<Index,const Leaf*> coarse;
    for (const auto& leaf:leaves)
      if (leaf.width==4) coarse.emplace(leaf.lower,&leaf);
    for(int k=0;k<4;++k) {
      DegreeMap& map=degrees[k];
      std::map<Entity,std::set<int>> sharers;
      std::map<Entity,int> firstOwner;
      for(const Leaf& leaf:leaves) for(const Entity& key:leaf.keys[k]) {
        // The basis and restrictions still see the unfolded endpoints.
        // The global degree and all masters in its trace use torus keys.
        const auto id=Canonical(key);
        sharers[id].insert(leaf.owner);
        firstOwner.try_emplace(id,leaf.owner);
        if(map.trace.count(id)) continue;
        Row rule;
        if (leaf.width==2 && !coarse.empty()) {
          // Only coarse cells meeting the unwrapped anchor can be
          // parents. CoarseTouches also checks the full oriented entity.
          std::array<std::array<int,2>,3> starts{};
          for (int d=0;d<3;++d) {
            int offset=key.lower[d]%4;
            if (offset<0) offset+=4;
            const int floor=key.lower[d]-offset;
            starts[d]={floor,offset==0 ? floor-4 : floor};
          }
          for (int i:starts[0]) for (int j:starts[1]) for (int l:starts[2]) {
            const auto parent=coarse.find({i,j,l});
            if (parent==coarse.end() || !CoarseTouches(key,*parent->second)) continue;
            Row candidate;
            for(const auto& [master,coefficient]:Restrict(key,*parent->second))
              Add(candidate,Canonical(master),coefficient);
            Require(rule.empty() || candidate==rule,"cochain AMR: disagreeing coarse trace restrictions");
            rule=std::move(candidate);
          }
        }
        if(rule.empty()) rule.emplace(id,1.);
        map.trace.emplace(id,std::move(rule));
      }
      for(const auto& item:map.trace) {
        const auto& [key,rule]=item;
        if(rule==Row{{key,1.}}) {
          map.index.emplace(key,int(map.keys.size()));
          map.keys.push_back(key);
          map.representativeOwner.push_back(firstOwner.at(key));
          sharedRanks[k]+=sharers.at(key).size()>1;
        } else ++hanging[k];
      }
      for(const Leaf& leaf:leaves) {
        std::vector<SparseRow> rows;
        for(const Entity& key:leaf.keys[k]) {
          SparseRow row;
          for(const auto& [x,v]:map.trace.at(Canonical(key))) row.emplace_back(map.index.at(x),v);
          rows.push_back(std::move(row));
        }
        local[k].push_back(std::move(rows));
      }
    }
    // For an independent degree, apply its signed boundary to the lower
    // degree traces to obtain the global derivative. The same operation
    // applied to every dependent degree is checked in Diagram(). Because
    // coarse interpolation and periodic identification have already
    // been applied to the lower-degree traces, contributions at a seam
    // can accumulate at one master with either incidence sign.
    for(int k=0;k<3;++k) for(const Entity& key:degrees[k+1].keys) {
      Row row;
      Boundary(key,[&](const Entity& b,double s){Accumulate(row,degrees[k].trace.at(Canonical(b)),s);});
      SparseRow coefficients;
      for(const auto& [x,v]:row) coefficients.emplace_back(degrees[k].index.at(x),v);
      global[k].push_back(std::move(coefficients));
      derivative[k].emplace(key,std::move(row));
    }
  }

  double Diagram(int k) const {
    // Check d_local P_k = P_(k+1) d_global on each leaf. If the
    // fine-to-coarse trace or the seam signs are inconsistent the same
    // master can get different circulation through adjacent leaves.
    double worst=0.;
    for(const Leaf& leaf:leaves) for(const Entity& key:leaf.keys[k+1]) {
      Row difference;
      Boundary(key,[&](const Entity& b,double s){Accumulate(difference,degrees[k].trace.at(Canonical(b)),s);});
      for(const auto& [master,s]:degrees[k+1].trace.at(Canonical(key)))
        Accumulate(difference,derivative[k].at(master),-s);
      worst=std::max(worst,MaxEntry(difference));
    }
    return worst;
  }

  double Square(int k) const {
    // The boundary of a boundary is empty. This tests C G and D C in the
    // assembled independent spaces, including every folded periodic key.
    double worst=0.;
    for(const auto& [entity,row]:derivative[k+1]) {
      Row composition;
      for(const auto& [master,s]:row) Accumulate(composition,derivative[k].at(master),s);
      worst=std::max(worst,MaxEntry(composition));
    }
    return worst;
  }

  static double RowValue(const SparseRow& row,const Values& source) {
    double value=0.;
    for(const auto& [i,w]:row) value+=w*source[i];
    return value;
  }

  Values Apply(int k,const Values& source) const {
    Values result;
    for(const auto& row:global[k]) result.push_back(RowValue(row,source));
    return result;
  }

  Values Transpose(int k,const Values& source) const {
    Values result(degrees[k].keys.size());
    for(size_t r=0;r<source.size();++r)
      for(const auto& [i,w]:global[k][r]) result[i]+=w*source[r];
    return result;
  }

  Values Metric(int k,const Values& source,bool dropHangingScatter=false) const {
    // For a vector in H(curl) or H(div), scaling of the basis is h^-k.
    // Hence the leaf metric is h^(3-2k) times a rational tensor Gram.
    // Only the real owner applies that leaf's P^T M_leaf P contribution.
    // Replicated values are used in this small test; MPI_Allreduce forms
    // the common result without importing ghost cells into the metric.
    Values result(degrees[k].keys.size());
    for(size_t l=0;l<leaves.size();++l) {
      const Leaf& leaf=leaves[l];
      if(leaf.owner!=PIC::ThisThread) continue;
      const double h=leaf.width*physicalTick,scale=k==1 ? h : 1./h;
      const auto& keys=leaf.keys[k];
      const auto& trace=local[k][l];
      Values at(keys.size());
      std::vector<Index> localIndex;
      for(size_t i=0;i<keys.size();++i) {
        at[i]=RowValue(trace[i],source);
        localIndex.push_back(LocalBasisIndex(leaf,keys[i]));
      }
      for(size_t i=0;i<keys.size();++i) {
        if(dropHangingScatter && !degrees[k].index.count(keys[i])) continue;
        double v=0.;
        const unsigned axes=keys[i].axes;
        for(size_t j=0;j<keys.size();++j) if(keys[j].axes==axes) {
          const double m=TensorMassEntry(axes,localIndex[i],localIndex[j],scale);
          v+=m*at[j];
        }
        for(const auto& [key,p]:trace[i]) result[key]+=p*v;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,result.data(),result.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return result;
  }
};

inline double Dot(const Values& a,const Values& b) {
  long double result=0.;
  for(size_t i=0;i<a.size();++i) result+=static_cast<long double>(a[i])*b[i];
  return double(result);
}

inline Values Diff(Values a,const Values& b) {
  for(size_t i=0;i<a.size();++i) a[i]-=b[i];
  return a;
}


} // namespace LinkedCochainAMR
