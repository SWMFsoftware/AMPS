#include "population_policy.h"
#include <set>
#include <tuple>

namespace PIC::ParticlePopulation {
CellPlan Plan(const Policy& policy,const Target& target,CellView cell,int species,
              Step,DrawSource& draws,bool referenceOrder) {
  CellPlan plan;
  try {
    // A mask built for another level or population policy cannot authorize
    // edits. Recompute both threshold integers and the count objective.
    const auto expected=BuildTarget(policy,cell.cell.level,target.raised);
    if(target.nominal!=expected.nominal || target.splitMax!=expected.splitMax ||
       target.mergeMax!=expected.mergeMax || target.splitGoal!=expected.splitGoal ||
       target.raised!=expected.raised) throw std::invalid_argument("stale population target");
    auto positive=[](double x) { return x>0 && std::isfinite(x); };
    // Two split passes can at most quadruple the eligible set. Check before
    // any conversion to the integer indices used by the legacy bin search.
    if(species<0 || (!cell.records && cell.size) || cell.size>std::numeric_limits<int>::max()/4 ||
       !positive(cell.base) || !positive(cell.volumeM3) || !positive(cell.numberUnit) ||
       !positive(cell.referenceVelocityPerUnit)) throw std::invalid_argument("invalid population cell");
    for(int d=0;d<3;++d) {
      const double width=cell.high[d]-cell.low[d];
      const double scale=std::max({std::abs(cell.high[d]),std::abs(cell.low[d]),width});
      if(!positive(width) || (policy.backend==Backend::PhaseSpace &&
         std::abs(width-(cell.high[0]-cell.low[0]))>32*std::numeric_limits<double>::epsilon()*scale))
        throw std::invalid_argument("invalid or noncubic population geometry");
    }
    Work work;
    std::set<RecordKey> keys;
    RecordKey highest=0;
    for(std::size_t i=0;i<cell.size;++i) {
      const auto& r=cell.records[i];
      highest=std::max(r.key,highest);
      if(!keys.insert(r.key).second) throw std::invalid_argument("duplicate population key");
      // Inlet arrivals are part of the particle ledger but are ineligible
      // for this push. The owner resolves species IDs and scope externally.
      if(r.species!=species || r.arrival) continue;
      if(!positive(r.w) || !positive(r.w/cell.base) || r.w/cell.base<1.e-50)
        throw std::invalid_argument("invalid represented population");
      for(int d=0;d<3;++d)
        if(!(cell.low[d]<=r.x[d] && r.x[d]<cell.high[d]) || !std::isfinite(r.v[d]))
          throw std::invalid_argument("invalid population position or velocity");
      work.push_back(r);
    }
    if(std::numeric_limits<RecordKey>::max()-highest<=70*std::uint64_t(cell.size))
      throw std::overflow_error("population key overflow");
    RecordKey next=highest+1;
    // Sort scratch only. Floating comparisons equate +/-0. The key breaks
    // ties solely for indistinguishable occurrences. Reference traces need
    // the measured list order to check the comparator's tie decisions.
    if(!referenceOrder)
      std::sort(work.begin(),work.end(),[](const Record& a,const Record& b) {
        return std::tie(a.x,a.v,a.w,a.key)<std::tie(b.x,b.v,b.w,b.key);
      });
    plan.before=work.size();
    long double w=0;
    for(const auto& r:work) w+=r.w;
    const long double density=w*cell.numberUnit/cell.volumeM3/1.e6L;
    if(!std::isfinite(density) || w>std::numeric_limits<double>::max())
      throw std::overflow_error("population density overflow");
    if(!work.empty()) {
      const bool allow=density>=policy.splitDensityFloorCm3;
      if(!allow && policy.splitting()) ++plan.refusals["density floor"];
      Kernel& kernel=policy.backend==Backend::Amps ? PlanAmps:PlanPhaseSpace;
      kernel({policy,target,cell,allow},work,next,draws,plan);
    }
    draws.Finish();
  } catch(const std::exception& e) { plan.error=e.what(); }
  if(!plan.error.empty()) plan.edits.clear();
  return plan;
}
}
