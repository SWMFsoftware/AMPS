#pragma once

#include "bounded_composite_nodal.h"
#include "composite_nodal.h"
#include <map>
#include <utility>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedMagnetic {
namespace N=CompositeNodal;

// Particle magnetic reconstruction on a fixed, bounded Cartesian mesh.
//
// Maxwell evolves the old magnetic *perturbation* b on physical leaves.
// E and its test functions use the constrained nodal trace P. The default
// magnetic gather uses the same P and one shared nodal value. The optional
// gather below permits different magnetic limits on the two levels. It
// never replaces P in an electric gather, current scatter, or curl.
//
// The linked advance already replicates the real leaf catalogue and b.
// Build interpolation indices once from that catalogue. No MPI images,
// ghost blocks, new field unknowns or writes to stored B are needed.
//
// Wall samples (physical box faces), per face:
//   interior-average  the volume average of the interior cells at the node
//                     (4 cells on a face of a uniform mesh, 2 on an edge,
//                     1 at a corner). Default.
//   prescribed        zero perturbation at the node (Settings::prescribedFaces).
//   ghost             the volume average over the interior cells and one
//                     mirror layer of ghost cells behind the face that
//                     holds the uniform background, i.e. zero perturbation
//                     (Settings::ghostFaces). This is the interior average
//                     times the share of the node's cells that lie inside
//                     the box: 1/2 per ghost face the node lies on. No ghost
//                     value is stored. With the electric field fixed on the
//                     wall (the pinned Maxwell closure) Faraday's law leaves
//                     such ghost cells at the background, and the discrete
//                     divergence of the cell field at the wall nodes,
//                     counted with the ghost cells, stays at its initial
//                     value of zero. With the characteristic closure the
//                     wall electric field changes and a background ghost
//                     layer is an imposed sample, not a solution.
// A node on a prescribed face is prescribed whatever its other faces are.
// All three samples are dimensionless weights on b; they carry no units.
// All scratch is filled before a cell-parallel deposit and read-only
// until every particle's old B has been cached for the mover.
class Plan {
  using Point=N::Point;
  using Vec=N::Vector;
  using Indices=std::array<std::size_t,8>;
  using Lookup=std::map<Point,std::size_t>;

  struct Interpolation {
    Indices donor{};
    std::array<double,8> weight{};
  };
  std::size_t physical=0;
  std::vector<std::size_t> pinned;
  // Wall masters of ghost faces that are not prescribed, ascending, with
  // the factor applied to their interior average: 0.5^(number of ghost
  // faces the node lies on) = interior cells / (interior + ghost cells).
  std::vector<std::pair<std::size_t,double>> ghost;
  // Indices [0,physical) select real leaf perturbations. Higher indices
  // refer to the topologically ordered virtual-centre rows below. A fine
  // ghost may depend on a restricted parent, never the other way round.
  std::vector<Interpolation> rows;
  std::vector<Vec> centres;
  std::vector<Indices> nodeCentres;
  std::vector<Vec> total;
  // Zero leaves the constrained gather in place. A positive entry names
  // one (level, point) result, shared by every same-level incident cell.
  std::vector<Indices> cornerSlot;

  // Integer coordinates use one finest-cell width as unit. A covered
  // parent at lower corner p has eight children at p + {0,1}^3.
  // Restriction is their physical volume average, not a second deposit.
  std::size_t Coarse(const Point& p,const Lookup& fine,Lookup& coarse) {
    if(const auto it=coarse.find(p);it!=coarse.end()) return it->second;
    Interpolation row;
    for(unsigned k=0;k<8;++k) {
      const auto child=fine.find(N::Corner({p,1},k));
      if(child==fine.end())
        throw N::UnsupportedNodalHierarchy("ECSIM_MAGNETIC_MISSING_PARENT_SUPPORT");
      row.donor[k]=child->second;
      row.weight[k]=0.125;
    }
    const auto index=physical+rows.size();
    rows.push_back(row);
    coarse.emplace(p,index);
    return index;
  }

  // For the missing centre at p+1/2, the containing coarse centre is
  // 1/4 coarse spacing away in each axis. The other bracketing centre
  // lies on the low side for even p, the high side for odd p. Thus a
  // tensor product of (3/4,1/4) reproduces every affine field exactly.
  // Keep the virtual value separate so adjacent fine vertices use the
  // very same interpolation, including at patch edges and corners.
  std::size_t Fine(const Point& p,const Lookup& fine,Lookup& coarse,Lookup& ghosts) {
    if(const auto it=fine.find(p);it!=fine.end()) return it->second;
    if(const auto it=ghosts.find(p);it!=ghosts.end()) return it->second;
    Interpolation row;
    for(unsigned k=0;k<8;++k) {
      Point q{};
      double weight=1.;
      for(int d=0;d<3;++d) {
        const bool far=(k>>d)&1u;
        q[d]=2*(p[d]/2)+(far ? (p[d]%2 ? 2 : -2) : 0);
        weight*=far ? .25 : .75;
      }
      row.donor[k]=Coarse(q,fine,coarse);
      row.weight[k]=weight;
    }
    const auto index=physical+rows.size();
    rows.push_back(row);
    ghosts.emplace(p,index);
    return index;
  }

  void BuildInterface(const std::vector<N::Leaf>& leaves,int extent) {
    // Uniform meshes have exactly the ordinary eight-centre stencil.
    // Avoid both extra work and a rounding change in their interiors.
    if(std::none_of(leaves.begin(),leaves.end(),[](const auto& l){return l.width==2;})) return;
    Lookup fine,coarse,ghosts;
    std::map<Point,unsigned> incident;
    for(std::size_t l=0;l<physical;++l) {
      const auto& leaf=leaves[l];
      if(leaf.width==2) {
        coarse.emplace(leaf.lower,l);
        continue;
      }
      // Geometry has already checked a complete, non-overlapping 2:1
      // tiling. Require one full coarse collar to avoid extrapolating
      // virtual centres outside the box or overriding a prescribed wall.
      if(leaf.width!=1 || extent%2)
        throw N::UnsupportedNodalHierarchy("ECSIM_MAGNETIC_REQUIRES_2_TO_1");
      for(int x:leaf.lower) if(x<2 || x>=extent-2)
        throw N::UnsupportedNodalHierarchy("ECSIM_MAGNETIC_REQUIRES_COARSE_COLLAR");
      fine.emplace(leaf.lower,l);
      for(unsigned c=0;c<8;++c) ++incident[N::Corner(leaf,c)];
    }
    if(fine.empty()) return;

    // At a 2:1 interface, fewer than eight fine cells meet a fine
    // corner. This also finds hanging midpoints, reentrant corners and
    // edge-only contacts without assuming the shape or size of a patch.
    cornerSlot.resize(physical);
    Lookup fineNodes,coarseNodes;
    for(std::size_t l=0;l<physical;++l) {
      const auto& leaf=leaves[l];
      auto& nodes=leaf.width==1 ? fineNodes : coarseNodes;
      for(unsigned c=0;c<8;++c) {
        const auto p=N::Corner(leaf,c);
        const auto count=incident.find(p);
        if(count==incident.end() || count->second==8) continue;
        const auto [it,fresh]=nodes.emplace(p,nodeCentres.size()+1);
        cornerSlot[l][c]=it->second;
        if(!fresh) continue;
        Indices ids{};
        for(unsigned k=0;k<8;++k) {
          Point lower=p;
          for(int d=0;d<3;++d) if((k>>d)&1u) lower[d]-=leaf.width;
          ids[k]=leaf.width==1 ? Fine(lower,fine,coarse,ghosts) : Coarse(lower,fine,coarse);
        }
        nodeCentres.push_back(ids);
      }
    }
    centres.resize(rows.size());
    total.resize(nodeCentres.size());
  }

public:
  Plan(const Settings& settings,const N::Operator& mesh,const std::vector<N::Leaf>& leaves,
       int extent):physical(leaves.size()) {
    if((settings.prescribedFaces&~AllFaces) || (settings.ghostFaces&~AllFaces) ||
       (settings.prescribedFaces&settings.ghostFaces) ||
       (settings.reconstruction!=Reconstruction::Constrained &&
        settings.reconstruction!=Reconstruction::LevelLocal))
      throw std::invalid_argument("ECSIM_INVALID_BOUNDED_MAGNETIC_SETTINGS");
    if(settings.prescribedFaces || settings.ghostFaces) for(std::size_t i=0;i<mesh.nodes.size();++i) {
      unsigned faces=0;
      for(int d=0;d<3;++d) {
        if(mesh.nodes[i][d]==0) faces|=1u<<(2*d);
        if(mesh.nodes[i][d]==extent) faces|=1u<<(2*d+1);
      }
      if(faces&settings.prescribedFaces) pinned.push_back(i);
      else if(faces&settings.ghostFaces) {
        // A node lies on at most one of the two faces of an axis. Each
        // ghost face it lies on doubles the number of cells in its average.
        double factor=1.;
        for(int d=0;d<3;++d) if(faces&settings.ghostFaces&(3u<<(2*d))) factor*=.5;
        ghost.emplace_back(i,factor);
      }
    }
    if(settings.reconstruction==Reconstruction::LevelLocal) BuildInterface(leaves,extent);
  }

  std::size_t PinnedCount() const {return pinned.size();}
  std::size_t GhostCount() const {return ghost.size();}
  std::size_t InterfaceCount() const {return total.size();}

  N::Values Prepare(const N::Operator& mesh,const N::Values& b,const Vec& background) {
    if(b.size()!=3*physical) throw std::invalid_argument("ECSIM_MAGNETIC_LEAF_SIZE");
    return Prepare(mesh.MagneticNodes(b),b,background);
  }

  // Same result from a nodal projection the caller already formed. nodal
  // must equal mesh.MagneticNodes(b) bit for bit (field_partition =
  // distributed supplies BoundedFieldStorage::FieldPartition::MagneticNodes).
  N::Values Prepare(N::Values nodal,const N::Values& b,const Vec& background) {
    if(b.size()!=3*physical) throw std::invalid_argument("ECSIM_MAGNETIC_LEAF_SIZE");
    // Suppress the perturbation only on the selected physical masters.
    // With E_wall = -U_0 x B_0 this makes the Lorentz force vanish there
    // for a reference particle at U_0. It is not a condition on the
    // Faraday update of the adjacent cell, nor a conducting body model.
    for(auto i:pinned) std::fill_n(nodal.data()+3*i,3,0.);
    // Ghost faces: the interior average becomes the average over the
    // interior cells and their zero-perturbation ghost images. An empty
    // list (the default) leaves every value and its rounding unchanged.
    for(const auto& [i,factor]:ghost) for(int d=0;d<3;++d) nodal[3*i+d]*=factor;
    for(std::size_t i=0;i<nodal.size();++i) nodal[i]+=background[i%3];

    const auto value=[&](std::size_t id,int d) {
      return id<physical ? b[3*id+d] : centres[id-physical][d];
    };
    for(std::size_t i=0;i<rows.size();++i) {
      centres[i]={};
      for(unsigned k=0;k<8;++k) for(int d=0;d<3;++d)
        centres[i][d]+=rows[i].weight[k]*value(rows[i].donor[k],d);
    }
    // Retain the original eight-term order. Add the uniform guide once
    // and only once, after interpolating the perturbation at centres.
    for(std::size_t i=0;i<total.size();++i) {
      total[i]=background;
      for(auto id:nodeCentres[i]) for(int d=0;d<3;++d) total[i][d]+=value(id,d)/8.;
    }
    return nodal;
  }

  // The physical leaves whose b enters the interface totals at the corners
  // of the given leaves: the closure total -> virtual centre -> parent ->
  // eight leaves of the rows above. Ascending, without duplicates. Used by
  // the owned field layout (bounded_owned_layout.h) to find ghost leaves.
  std::vector<std::size_t> InterfaceDonorLeaves(const std::vector<std::size_t>& leaves) const {
    std::vector<std::size_t> donors;
    if(cornerSlot.empty()) return donors;
    std::vector<char> seen(rows.size());
    std::vector<std::size_t> pending;
    for(auto leaf:leaves) for(unsigned c=0;c<8;++c)
      if(const auto slot=cornerSlot[leaf][c])
        pending.insert(pending.end(),nodeCentres[slot-1].begin(),nodeCentres[slot-1].end());
    while(!pending.empty()) {
      const auto id=pending.back();
      pending.pop_back();
      if(id<physical) {donors.push_back(id); continue;}
      if(seen[id-physical]) continue;
      seen[id-physical]=1;
      pending.insert(pending.end(),rows[id-physical].donor.begin(),rows[id-physical].donor.end());
    }
    std::sort(donors.begin(),donors.end());
    donors.erase(std::unique(donors.begin(),donors.end()),donors.end());
    return donors;
  }

  const Vec* InterfaceField(std::size_t leaf,unsigned corner) const {
    if(cornerSlot.empty()) return nullptr;
    const auto slot=cornerSlot[leaf][corner];
    return slot ? &total[slot-1] : nullptr;
  }

  // ---- owned field layout (stage 3, bounded_owned_layout.h) ---------------
  // The interface work that the corners of a set of leaves read: the node
  // totals at their interface corners (total index = slot-1) and the closure
  // of virtual-centre rows behind them. Both ascending. Ascending row index
  // is a valid evaluation order: a row's virtual donors are always created,
  // and so numbered, before the row itself (Coarse and Fine above).
  struct Subset {std::vector<std::size_t> rows,totals;};
  Subset InterfaceSubset(const std::vector<std::size_t>& leaves) const {
    Subset subset;
    if(cornerSlot.empty()) return subset;
    std::vector<char> seenTotal(total.size()),seenRow(rows.size());
    std::vector<std::size_t> pending;
    for(auto leaf:leaves) for(unsigned c=0;c<8;++c)
      if(const auto slot=cornerSlot[leaf][c]) if(!seenTotal[slot-1]) {
        seenTotal[slot-1]=1;
        pending.insert(pending.end(),nodeCentres[slot-1].begin(),nodeCentres[slot-1].end());
      }
    while(!pending.empty()) {
      const auto id=pending.back();
      pending.pop_back();
      if(id<physical || seenRow[id-physical]) continue;
      seenRow[id-physical]=1;
      pending.insert(pending.end(),rows[id-physical].donor.begin(),rows[id-physical].donor.end());
    }
    for(std::size_t i=0;i<seenTotal.size();++i) if(seenTotal[i]) subset.totals.push_back(i);
    for(std::size_t i=0;i<seenRow.size();++i) if(seenRow[i]) subset.rows.push_back(i);
    return subset;
  }

  // The rows and totals of a subset, with the expressions and term orders
  // of Prepare, into caller storage sized as this plan's (CentreCount and
  // InterfaceCount). b is read at the physical donors of the subset only;
  // virtual centres are read from centresOut. Entries outside the subset
  // are not written.
  void EvaluateInterface(const Subset& subset,const N::Values& b,const Vec& background,
                         std::vector<Vec>& centresOut,std::vector<Vec>& totalOut) const {
    const auto value=[&](std::size_t id,int d) {
      return id<physical ? b[3*id+d] : centresOut[id-physical][d];
    };
    for(auto i:subset.rows) {
      centresOut[i]={};
      for(unsigned k=0;k<8;++k) for(int d=0;d<3;++d)
        centresOut[i][d]+=rows[i].weight[k]*value(rows[i].donor[k],d);
    }
    for(auto i:subset.totals) {
      totalOut[i]=background;
      for(auto id:nodeCentres[i]) for(int d=0;d<3;++d) totalOut[i][d]+=value(id,d)/8.;
    }
  }
  // The same into this plan's own storage (the owned prepare, step 3.4).
  void PrepareInterface(const Subset& subset,const N::Values& b,const Vec& background) {
    EvaluateInterface(subset,b,background,centres,total);
  }
  // Witness runs of the owned step: NaN in every virtual centre and total,
  // so a read outside the subset evaluated next shows as NaN.
  void PoisonInterface() {
    const double nan=std::numeric_limits<double>::quiet_NaN();
    std::fill(centres.begin(),centres.end(),Vec{nan,nan,nan});
    std::fill(total.begin(),total.end(),Vec{nan,nan,nan});
  }
  std::size_t CentreCount() const {return centres.size();}
  const Vec& Total(std::size_t index) const {return total[index];}
  // The pinned masters, ascending (Prepare zeroes their perturbation).
  const std::vector<std::size_t>& Pinned() const {return pinned;}
  // The ghost-face masters, ascending, with their factors (Prepare scales
  // their perturbation). The owned field layout does not apply them; the
  // bounded advance refuses ghost faces on that route.
  const std::vector<std::pair<std::size_t,double>>& Ghost() const {return ghost;}
};
}
