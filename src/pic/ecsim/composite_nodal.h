#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

#include "periodic_field_keys.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal {

using Point = std::array<int,3>;          // integer ticks on the physical AMPS tree
using Vector = std::array<double,3>;
using Values = std::vector<double>;
using Row = std::map<std::size_t,double>;

struct Leaf {
  Point lower;
  int width;
};

inline Point Corner(const Leaf& leaf, unsigned corner) {
  auto point=leaf.lower;
  for (int d=0;d<3;++d)
    if (corner&(1u<<d)) point[d]+=leaf.width;
  return point;
}

inline double CIC(const Vector& relative, unsigned corner) {
  double result=1.;
  for(int d=0;d<3;++d) result*=(corner&(1u<<d)) ? relative[d] : 1.-relative[d];
  return result;
}

// The driver can catch this type before starting a field solve or particle
// push. An inconsistent trace would let a particle sample two different
// electric fields at the same interface point, depending on its owner.
class UnsupportedNodalHierarchy : public std::invalid_argument {
public:
  using std::invalid_argument::invalid_argument;
};

namespace Detail {

// A trace maps one geometric corner to scalar weights on other corners.
// During construction the keys may include hanging corners. The final
// rows use only independent masters. The same weights apply to E_x, E_y
// and E_z, so a single scalar trace suffices.
using Trace = std::map<Point,double>;

// Compute origin + h floor((x - origin)/h) in integer ticks. Correct
// the signed C++ remainder so a point below the origin selects the cell
// to its left. Use wide arithmetic for candidates across the periodic
// seam or just outside the representable bounded coordinates.
inline long long LatticeFloor(long long x, int origin, int h) {
  const long long remainder=(x-origin)%h;
  return x-(remainder<0 ? remainder+h : remainder);
}

// A periodic axis identifies x with x + m period. Use the half-open
// interval [origin, origin + period) so opposite faces share a single
// master key. On a bounded axis the original coordinate is the key.
inline int WrapTick(long long x, int period, int origin) {
  if (period) return static_cast<int>(origin+(x-LatticeFloor(x,origin,period)));
  if (x<std::numeric_limits<int>::min() || x>std::numeric_limits<int>::max())
    throw UnsupportedNodalHierarchy("composite nodal: coordinate outside the tick range");
  return static_cast<int>(x);
}

// Canonicalize a corner key without changing leaf widths, volumes or the
// unwrapped coordinates used to evaluate the shape functions.
inline Point PhysicalPoint(Point x, const PeriodicFieldKeys& keys) {
  for (int d=0;d<3;++d) x[d]=WrapTick(x[d],keys.period[d],keys.origin[d]);
  return x;
}

// Construct the prolongation P from independent electric masters e to
// electric values P e at physical leaf corners. At a 2:1 join the fine
// face trace must be the restriction of the coarse trilinear field. For
// a hanging point p in a coarse cell with lower corner a and width h,
// evaluate the eight CIC weights at xi = (p - a)/h. The resulting row
// interpolates the coarse corner values at p. Any constrained source
// corners are expanded recursively onto masters. Comparing the expanded
// rows ensures that every incident leaf gives the same trace. The curl,
// particle gather and transpose scatter all use this same P.
inline std::map<Point,Trace> BuildTraces(const std::vector<Leaf>& leaves,
                                        double tick, int coarseWidth,
                                        const PeriodicFieldKeys& keys) {
  if (leaves.empty() || !(tick>0.) || !std::isfinite(tick) || coarseWidth<=0)
    throw UnsupportedNodalHierarchy("composite nodal: invalid hierarchy scale");

  // Index only widths actually present. Each width must divide the
  // declared base width by a power of two, as it does on the AMPS octree.
  // A uniform comparison can consist entirely of a finer level.
  std::map<int,std::set<Point>> origins;
  int largest=0;
  for (const auto& leaf:leaves) {
    if (leaf.width<=0 || coarseWidth%leaf.width)
      throw UnsupportedNodalHierarchy("composite nodal: inconsistent leaf width");
    const int ratio=coarseWidth/leaf.width;
    if (ratio&(ratio-1))
      throw UnsupportedNodalHierarchy("composite nodal: leaf widths must be dyadic");
    largest=std::max(largest,leaf.width);
  }
  // A bounded mesh may be translated in tick coordinates. Fix its
  // lattice phase with a coarsest leaf. In periodic directions the box
  // origin fixes that phase, and the period must contain an integer
  // number of coarsest cells so that translations preserve the lattice.
  const auto& anchor=*std::find_if(leaves.begin(),leaves.end(),
      [largest](const Leaf& leaf) { return leaf.width==largest; });
  Point origin=anchor.lower;
  for (int d=0;d<3;++d) {
    const int period=keys.period[d];
    if (period<0 || (period && (period%largest ||
        static_cast<long long>(keys.origin[d])+period>std::numeric_limits<int>::max())))
      throw UnsupportedNodalHierarchy("composite nodal: invalid periodic lattice");
    if (period) origin[d]=keys.origin[d];
  }

  // Use actual physical leaves. Including a periodic image would count
  // its volume and field response a second time. At each canonical corner
  // keep the finest incident corner width so a later coarser neighbour
  // can constrain the trace and be checked for 2:1 balance.
  std::map<Point,int> finestAtCorner;
  for (const auto& leaf:leaves) {
    for (int d=0;d<3;++d) {
      const long long lo=leaf.lower[d], hi=lo+leaf.width;
      if (hi>std::numeric_limits<int>::max() ||
          LatticeFloor(lo,origin[d],leaf.width)!=lo ||
          (keys.period[d] && (lo<origin[d] || hi>static_cast<long long>(origin[d])+keys.period[d])))
        throw UnsupportedNodalHierarchy("composite nodal: misaligned or nonphysical leaf");
    }
    if (!origins[leaf.width].insert(leaf.lower).second)
      throw UnsupportedNodalHierarchy("composite nodal: duplicate physical leaf");
    for (unsigned c=0;c<8;++c) {
      const Point point=PhysicalPoint(Corner(leaf,c),keys);
      auto [entry,inserted]=finestAtCorner.try_emplace(point,leaf.width);
      if (!inserted) entry->second=std::min(entry->second,leaf.width);
    }
  }
  if (origins.size()>1 && largest!=coarseWidth)
    throw UnsupportedNodalHierarchy("composite nodal: coarsest width must match the mixed mesh");
  // On a common aligned dyadic lattice an overlap is either a duplicate
  // leaf at the same width or an active coarser leaf covering this leaf.
  // Find the latter by looking up the unique ancestor at each coarser
  // width. Covered coarse cells must never contribute to the composite
  // volume or curl.
  for (const auto& leaf:leaves) {
    for (auto level=origins.upper_bound(leaf.width);level!=origins.end();++level) {
      Point parent{};
      for (int d=0;d<3;++d)
        parent[d]=WrapTick(LatticeFloor(leaf.lower[d],origin[d],level->first),0,0);
      if (level->second.count(parent))
        throw UnsupportedNodalHierarchy("composite nodal: overlapping physical leaves");
    }
  }

  // A point inside a lattice interval has one candidate lower coordinate.
  // On a grid plane it has two, one on each side. The Cartesian product
  // therefore covers every incident coarse cell, including edge and
  // corner contacts, without traversing the entire mesh.
  std::map<Point,std::vector<Trace>> constraints;
  for (const auto& [point,finest]:finestAtCorner) {
    for (auto level=origins.upper_bound(finest);level!=origins.end();++level) {
      const int h=level->first;
      std::array<std::array<long long,2>,3> starts{};
      std::array<int,3> count{};
      for (int d=0;d<3;++d) {
        const auto lower=LatticeFloor(point[d],origin[d],h);
        starts[d]={lower,lower-h};
        count[d]=lower==point[d] ? 2 : 1;
      }
      // Use the wrapped coordinate only for the cell lookup. The
      // interpolation coordinate (point - lower)/h belongs to the
      // local unwrapped cell chart and remains in [0,1] at the seam.
      for (int i=0;i<count[0];++i) for (int j=0;j<count[1];++j) for (int k=0;k<count[2];++k) {
        const std::array<long long,3> lower{starts[0][i],starts[1][j],starts[2][k]};
        bool outside=false;
        for (int d=0;d<3;++d)
          outside|=!keys.period[d] && lower[d]<std::numeric_limits<int>::min();
        if (outside) continue;
        Point key{};
        Vector relative{};
        for (int d=0;d<3;++d) {
          key[d]=WrapTick(lower[d],keys.period[d],keys.origin[d]);
          relative[d]=double(point[d]-lower[d])/h;
        }
        if (!level->second.count(key)) continue;
        if (h/finest>2)
          throw UnsupportedNodalHierarchy("composite nodal: neighbour width jump exceeds 2:1");
        // A shared coarse vertex yields the identity row. Keep only
        // nontrivial constraints, including all candidates where several
        // coarse cells meet the point. Coalesce periodic copies of a
        // source corner before comparing candidates.
        Trace row;
        for (unsigned c=0;c<8;++c)
          if (const double weight=CIC(relative,c);weight!=0.)
            row[PhysicalPoint(Corner({key,h},c),keys)]+=weight;
        if (row!=Trace{{point,1.}}) constraints[point].push_back(std::move(row));
      }
    }
  }

  // Memoize completed rows so an intermediate corner is resolved once.
  // The active set detects a revisit while that corner is still being
  // expanded. In a valid hierarchy those dependencies terminate at
  // unconstrained vertices. If a row has coefficients w_q and corner q
  // has the resolved row P_q, the resolved row here is sum_q w_q P_q.
  std::map<Point,Trace> rules;
  std::set<Point> active;
  std::function<const Trace&(const Point&)> resolve = [&](const Point& point) -> const Trace& {
    if (const auto done=rules.find(point);done!=rules.end()) return done->second;
    const auto candidates=constraints.find(point);
    if (candidates==constraints.end()) return rules.emplace(point,Trace{{point,1.}}).first->second;
    if (!active.insert(point).second)
      throw UnsupportedNodalHierarchy("composite nodal: cyclic hanging-node constraint");
    Trace result;
    for (const auto& row:candidates->second) {
      Trace folded;
      for (const auto& [child,weight]:row)
        for (const auto& [master,share]:resolve(child)) folded[master]+=weight*share;
      // Ratios and weights here are dyadic. With 2:1 balance these short
      // rows compare exactly, independent of which incident leaf owns them.
      if (!result.empty() && folded!=result)
        throw UnsupportedNodalHierarchy("composite nodal: incompatible coarse traces");
      result=std::move(folded);
    }
    active.erase(point);
    return rules.emplace(point,std::move(result)).first->second;
  };
  for (const auto& [point,finest]:finestAtCorner) resolve(point);
  return rules;
}

} // namespace Detail

class Operator {
  std::vector<std::array<Row,8>> trace;
  std::vector<std::array<Row,3>> curl;
  std::vector<double> leafVolume;
  double tick;

public:
  std::vector<Point> nodes;
  Values volume;

  Operator(const std::vector<Leaf>& leaves, double tickSize, int coarseWidth,
           const PeriodicFieldKeys& keys={}) : tick(tickSize) {
    const auto rules=Detail::BuildTraces(leaves,tick,coarseWidth,keys);
    // Number independent masters in physical-key order. Hanging corners
    // contribute weights to these rows and have no separate electric
    // unknown. Keep leaves in caller order for cell-centred B and particle
    // location, with three Cartesian components per master or leaf.
    std::map<Point,std::size_t> masters;
    for(const auto& [point,row]:rules)
      if(row==Detail::Trace{{point,1.}}) {
        masters.emplace(point,nodes.size());
        nodes.push_back(point);
      }
    volume.resize(3*nodes.size());
    trace.resize(leaves.size());
    curl.resize(leaves.size());
    for(std::size_t l=0;l<leaves.size();++l) {
      const auto& cell=leaves[l];
      const double h=cell.width*tick;
      const double w=h*h*h;
      leafVolume.push_back(w);
      for(unsigned c=0;c<8;++c) {
        // D = diag(P^T V_corner 1), where each leaf contributes h^3/8
        // per corner and component. Since each trace sums to one, master
        // volumes sum to the physical volume in each component. These
        // weights define the electric part of the discrete field energy.
        for(const auto& [point,s]:rules.at(Detail::PhysicalPoint(Corner(cell,c),keys))) {
          const auto i=masters.at(point);
          trace[l][c][i]+=s;
          for(int d=0;d<3;++d) volume[3*i+d]+=w*s/8.;
          for(int d=0;d<3;++d) {
            const int a=(d+1)%3,b=(d+2)%3;
            const auto sign=[c](int axis) { return (c&(1u<<axis)) ? 1. : -1.; };
            // L = C P takes the average curl of the trilinear electric
            // field in the Cartesian leaf. For cyclic axes (d,a,b),
            // (L e)_d = delta_a E_b - delta_b E_a, with each delta the
            // upper-minus-lower face average divided by h. A trilinear
            // face integral uses the mean of its four corners, so the
            // signed coefficient of a corner is 1/(4 h) times its trace.
            curl[l][d][3*i+b]+=sign(a)*s/(4*h);
            curl[l][d][3*i+a]-=sign(b)*s/(4*h);
          }
        }
      }
    }
  }

  // Read-only leaf rows for preconditioner assembly. These rows have already
  // folded hanging corners and identified periodic copies. Products such as
  // (C^T V C)_ii must use the combined master coefficient before squaring.
  const auto& CornerTrace(std::size_t l) const { return trace.at(l); }
  const auto& CurlRows(std::size_t l) const { return curl.at(l); }
  double CellVolume(std::size_t l) const { return leafVolume.at(l); }

  Row Shape(std::size_t l, const Leaf& cell, const Vector& position) const {
    // Compose the leaf-local CIC row S_p with P, using the particle
    // position in the same unwrapped chart as the leaf. Gather applies
    // G_p = S_p P, while Scatter applies G_p^T with the caller's particle
    // charge and weight. The transpose pairing makes the grid power
    // e^T G_p^T (q w v) equal to the particle power (q w v)^T G_p e.
    Vector x{};
    for(int d=0;d<3;++d) x[d]=(position[d]/tick-cell.lower[d])/cell.width;
    Row weights;
    for(unsigned c=0;c<8;++c)
      for(const auto& [i,p]:trace[l][c]) weights[i]+=p*CIC(x,c);
    return weights;
  }

  static Vector Gather(const Row& shape, const Values& field) {
    Vector value{};
    for(const auto& [i,w]:shape)
      for(int d=0;d<3;++d) value[d]+=w*field[3*i+d];
    return value;
  }

  static void Scatter(const Row& shape, const Vector& value, double scale, Values& out) {
    for(const auto& [i,w]:shape)
      for(int d=0;d<3;++d) out[3*i+d]+=scale*w*value[d];
  }

  Values Curl(const Values& electric) const {
    Values out(3*trace.size());
    for(std::size_t l=0;l<curl.size();++l)
      for(int d=0;d<3;++d)
        for(const auto& [i,coefficient]:curl[l][d]) out[3*l+d]+=coefficient*electric[i];
    return out;
  }

  Values CurlTranspose(const Values& magnetic) const {
    // Return L^T V_B b, where V_B contains the full leaf volume for
    // each magnetic component. Then b^T V_B L e = e^T L^T V_B b.
    // This is the integrated Ampère curl. Applying D^-1 converts it
    // to the magnetic contribution per master electric volume. In
    // midpoint Gaussian units this pairing balances the curl work of
    // Faraday's -c L e with that of Ampère's +c D^-1 L^T V_B b.
    Values out(volume.size());
    for(std::size_t l=0;l<curl.size();++l)
      for(int d=0;d<3;++d)
        for(const auto& [i,coefficient]:curl[l][d])
          out[i]+=coefficient*leafVolume[l]*magnetic[3*l+d];
    return out;
  }

  // The cell-centre Gauss diagnostic uses net electric flux divided by the
  // full Cartesian leaf volume. The integral of a trilinear field normal to
  // a face is its four-corner mean times h^2, so div E = sum_c,d
  // sign(c,d) (P E)_{c,d}/(4 h). Volumetric charge on the same leaves
  // enters the Gauss residual as div E - 4*pi*rho in Gaussian units. Here
  // h = cbrt(leafVolume) and the volume is the whole Maxwell cell. This
  // function returns the electric flux density contribution only. Using
  // it in an exact Gauss constraint would also require the actual
  // coarse-fine Ampère curl to satisfy D_c D^-1 L^T V_B = 0 and the
  // particle and boundary current to close the same charge balance.
  Values ElectricDivergence(const Values& electric) const {
    Values result(trace.size());
    for (std::size_t l=0;l<trace.size();++l) {
      for (unsigned c=0;c<8;++c) {
        const auto value=Gather(trace[l][c],electric);
        for (int d=0;d<3;++d)
          result[l]+=(c&(1u<<d) ? 1. : -1.)*value[d];
      }
      result[l]/=4.*std::cbrt(leafVolume[l]);
    }
    return result;
  }

  Values MagneticNodes(const Values& centered) const {
    // A leaf-volume weighted nodal projection supplies one old magnetic
    // field to both rotation and mover. This bounded closure extends the
    // usual eight-centre average to hanging nodes and physical walls.
    Values out(volume.size());
    for(std::size_t l=0;l<trace.size();++l)
      for(const auto& shape:trace[l])
        for(const auto& [i,p]:shape)
          for(int d=0;d<3;++d) out[3*i+d]+=leafVolume[l]*p*centered[3*l+d]/8.;
    for(std::size_t i=0;i<out.size();++i) out[i]/=volume[i];
    return out;
  }

  std::vector<Row> AffineMagneticProjection(const std::vector<Leaf>& leaves,
                                             const PeriodicFieldKeys& keys) const {
    // This optional reconstruction changes the old B sample, which
    // affects both the rotation response and the drift. Start from each
    // master's contribution in the volume-weighted average. Find the
    // smallest weighted change that reproduces all affine fields.
    //
    // For normalized weights w0 with centroid displacement mu and
    // covariance Q, the corrected coefficient is
    // w = w0 [1 - (d-mu)^T Q^-1 mu]. It keeps sum w = 1 and sets
    // sum w d = 0. The symmetrically supported uniform nodes have mu=0.
    // Displacements are measured in unwrapped, local ticks. A global
    // affine field in a seam-normal direction is not periodic.
    std::vector<Row> rows(nodes.size());
    for (std::size_t l=0;l<leaves.size();++l)
      for (const auto& local:trace[l])
        for (const auto& [i,p]:local) rows[i][l]+=p*leafVolume[l]/(8*volume[3*i]);
    // At a closed box face the incident centres can all lie on one plane.
    // No weights on that plane can reproduce an affine normal gradient at
    // the wall. Extend the physical support inward by one vertex ring,
    // keeping a volume-weighted prior for the constrained moment fit below.
    // This extrapolates B to the wall for the force/response gather. It is
    // independent of the PEC tangential constraint on the electric solve.
    if(keys.period==Point{} && !nodes.empty()) {
      Point lo=nodes.front(),hi=lo;
      for(const auto& p:nodes) for(int d=0;d<3;++d) {
        lo[d]=std::min(lo[d],p[d]); hi[d]=std::max(hi[d],p[d]);
      }
      const auto incident=rows;
      for(std::size_t i=0;i<nodes.size();++i) {
        bool wall=false;
        for(int d=0;d<3;++d) wall|=nodes[i][d]==lo[d] || nodes[i][d]==hi[d];
        if(!wall) continue;
        Row support;
        for(const auto& entry:incident[i]) for(const auto& vertex:trace[entry.first])
          for(const auto& master:vertex) for(const auto& neighbor:incident[master.first])
            support.emplace(neighbor.first,leafVolume[neighbor.first]);
        double total=0.;
        for(const auto& entry:support) total+=entry.second;
        for(auto& entry:support) entry.second/=total;
        rows[i]=std::move(support);
      }
    }
    for (std::size_t i=0;i<nodes.size();++i) {
      const auto offset=[&](std::size_t l) {
        Vector displacement{};
        for (int d=0;d<3;++d) {
          double x=leaves[l].lower[d]+.5*leaves[l].width-nodes[i][d];
          const int count=keys.period[d];
          if (count) x-=count*std::floor(x/count+.5);
          displacement[d]=x;
        }
        return displacement;
      };
      Vector mean{};
      for (const auto& [l,w]:rows[i]) {
        const auto dx=offset(l);
        for (int d=0;d<3;++d) mean[d]+=w*dx[d];
      }
      if (mean==Vector{}) continue;
      std::array<Vector,3> chol{};
      for (const auto& [l,w]:rows[i]) {
        const auto dx=offset(l);
        for (int d=0;d<3;++d) for (int e=0;e<=d;++e)
          chol[d][e]+=w*(dx[d]-mean[d])*(dx[e]-mean[e]);
      }
      // Invert Q through its Cholesky factor. Unsupported stencils
      // with coincident or coplanar samples need a different closure.
      for (int d=0;d<3;++d) for (int e=0;e<=d;++e) {
        for (int q=0;q<e;++q) chol[d][e]-=chol[d][q]*chol[e][q];
        if (d==e) {
          if (!(chol[d][e]>0.) || !std::isfinite(chol[d][e]))
            throw std::logic_error("composite nodal: singular affine magnetic support");
          chol[d][e]=std::sqrt(chol[d][e]);
        } else chol[d][e]/=chol[e][e];
      }
      auto correction=mean;
      for (int d=0;d<3;++d) {
        for (int e=0;e<d;++e) correction[d]-=chol[d][e]*correction[e];
        correction[d]/=chol[d][d];
      }
      for (int d=2;d>=0;--d) {
        for (int e=d+1;e<3;++e) correction[d]-=chol[e][d]*correction[e];
        correction[d]/=chol[d][d];
      }
      for (auto& [l,w]:rows[i]) {
        const auto dx=offset(l);
        double scale=1.;
        for (int d=0;d<3;++d) scale-=(dx[d]-mean[d])*correction[d];
        w*=scale;
      }
    }
    return rows;
  }

  double MagneticEnergyNorm(const Values& b) const {
    double norm=0.;
    for(std::size_t l=0;l<leafVolume.size();++l)
      for(int d=0;d<3;++d) norm+=leafVolume[l]*b[3*l+d]*b[3*l+d];
    return norm;
  }
};

} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal
