#pragma once
#include "population_geometry.h"
#include "population_owner.h"
#include "population_policy.h"
#include <functional>

namespace PIC::ParticlePopulation {
// The planner accepts a fixed, body-free Cartesian geometry. The solver
// supplies species indices explicitly. A key's species number does not
// encode the sign of charge, and ions and electrons never share a tuple.
// The optional callbacks access immutable, precomputed local information.
// They must not perform collectives or request a remote marker list.
struct SelectionContext {
  int ion=-1,electron=-1;
  bool centralPatch=false;
  Vec origin{},imposedB{};
  double halfWidth=0,coarseWidth=0,windX=0;
  std::function<Vec(CellKey)> previousField;
  std::function<bool(CellKey)> inCollar;
};

struct SelectionCounts {
  std::uint64_t selected=0,masked=0,draws=0,fieldVeto=0;
};

// For isolated owner and shadow tests. The caller binds this planner to
// one immutable request, then discards it, including the per-rank counts.
// In particular these masks do not grant authority to resample near a
// charged surface. OwnerController refuses bodies at the capability gate.
class BodyFreePlanner final: public OwnerPlanner {
  Policy policy;
  SelectionContext mesh;
  Step step;
  std::uint64_t seed;
  const bool restricted;
  SelectionCounts counts_{};

  bool selected(const CellView& cell,int species) {
    const bool ion=species==mesh.ion, electron=species==mesh.electron;
    if(!ion && !electron) throw std::invalid_argument("unmapped population species");
    if((ion && policy.species==Species::Electrons) ||
       (electron && policy.species==Species::Ions)) return false;
    if(policy.scope==Scope::All) return true;
    if(cell.cell.level) return false;
    if(!restricted) return true;
    Vec low,high,width,centre;
    for(int d=0;d<3;++d) {
      low[d]=cell.low[d]-mesh.origin[d];
      high[d]=cell.high[d]-mesh.origin[d];
      width[d]=high[d]-low[d];
      centre[d]=low[d]+.5*width[d];
    }
    const auto region=CoarseRegions(low,high,mesh.halfWidth,mesh.coarseWidth);
    if(!(policy.scope==Scope::DownstreamCoarse?region.downstream:region.combined())) return false;
    if(electron) {
      // Forecast only. A straight line through any point in the closed
      // cell can touch the patch when the line through the centre touches
      // the box expanded by the half-cell widths. Test both orientations
      // of the imposed and the current pre-control fields. Veto if either
      // direction is unresolved, even on an empty eligible electron cell.
      const double buffer=mesh.halfWidth+2*mesh.coarseWidth;
      if(BufferedLine(centre,width,buffer,mesh.imposedB)!=LineTest::Clear ||
         BufferedLine(centre,width,buffer,mesh.previousField(cell.cell))!=LineTest::Clear) {
        ++counts_.fieldVeto;
        return false;
      }
    }
    return true;
  }
public:
  BodyFreePlanner(Policy p,SelectionContext context,const OwnerRequest& request,std::uint64_t streamSeed)
      :policy(p),mesh(std::move(context)),step(request.step),seed(streamSeed),
       restricted(p.scope==Scope::DownstreamCoarse || p.scope==Scope::DownstreamLateralCoarse) {
    const auto error=ValidatePolicy(policy);
    if(!error.empty()) throw std::invalid_argument(error);
    if(mesh.ion<0 || mesh.electron<0 || mesh.ion==mesh.electron)
      throw std::invalid_argument("population requires distinct ion and electron species");
    if(policy.targetPolicy==TargetPolicy::Interface && !mesh.inCollar)
      throw std::invalid_argument("interface targeting requires a covered-parent collar");
    if(restricted && !(mesh.centralPatch && mesh.windX<0 && std::isfinite(mesh.windX) &&
                       mesh.halfWidth>0 && mesh.coarseWidth>0 && std::isfinite(mesh.halfWidth+2*mesh.coarseWidth)))
      throw std::invalid_argument("restricted population scope requires a central patch and negative x wind");
    if(restricted && policy.species!=Species::Ions &&
       (request.mode!=OwnerMode::Shadow || !mesh.previousField))
      throw std::invalid_argument("restricted electron scope requires shadow and local field");
  }
  const SelectionCounts& counts() const { return counts_; }
  CellPlan operator()(CellView cell,int species) override {
    if(!selected(cell,species)) {
      ++counts_.masked;
      CellPlan skip;
      for(std::size_t i=0;i<cell.size;++i) if(!cell.records[i].arrival) ++skip.before;
      skip.afterHeavy=skip.afterSplit=skip.afterMerge=skip.before;
      return skip;
    }
    ++counts_.selected;
    const bool collar=policy.targetPolicy==TargetPolicy::Interface && cell.cell.level==0 &&
                      mesh.inCollar(cell.cell);
    KeyedDraws draws(seed,cell.cell,species,step);
    auto plan=Plan(policy,BuildTarget(policy,cell.cell.level,collar),cell,species,step,draws);
    counts_.draws+=draws.count();
    return plan;
  }
};
}
