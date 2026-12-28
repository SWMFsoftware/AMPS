#pragma once

// Fixed C16 wind experiments. These diagnostics run on the *actual*
// represented weights, including conversion through AMPS binary64 storage.
// They do not estimate the live continuity defect. The separately recorded
// charge increments can be compared with a matched OFF history after the
// distributed assembly of all contributions to each independent master.
#include "population_charge.h"
#include "population_selection.h"
#include "../ecsim/composite_nodal.h"
#include <array>
#include <bitset>
#include <map>
#include <set>
#include <stdexcept>

namespace PIC::ParticlePopulation::Wind {
using Count=std::uint64_t;
using Real=long double;
constexpr unsigned baseCells=16,lateBegin=401;
constexpr double centre=2,patch=1,h=4./baseCells;
constexpr Real momentTolerance=2.e-13L;

// Counts are per physical leaf, with inserted ions in the census but
// protected from edits on their arrival push. Lateral means lateral-only:
// summing the two rows therefore gives the union exactly once. Layers
// count x from the downstream wall, with no assumption about MPI layout.
enum Field : unsigned { Cells, Before, After, Arrivals, Selected, Triggered, Idle, Active, NFields };
using Layer=std::array<Count,NFields>;
using Layers=std::array<Layer,2*baseCells>;
enum Metric : unsigned { CornerRel, DiagonalRel, CornerAbs, Peak, Excess, LatePeak, LateExcess, NMetrics };
using Maxima=std::array<Real,NMetrics>;

inline void Expect(bool valid,const char* reason) {
  if (!valid) throw std::runtime_error(reason);
}

// All possible positive contact CIC taps lie within one fine spacing
// of the trajectory sphere in each coordinate. Protect the ENTIRE fine
// store, even the centres that have never received charge. Trace all
// eight corners of each such cell through the actual bounded operator's
// hanging-node map, including masters across rank and patch boundaries.
// No field or particle values are needed. Integer ticks are h/2 in the
// solver box [0,4]^3, with the Moon at (2,2,2).
namespace TraceGrid=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
class SphereMask {
  std::bitset<baseCells*baseCells*baseCells> allowed;
public:
  const double radius;
  SphereMask(double r,const std::vector<TraceGrid::Leaf>& leaves):radius(r) {
    constexpr double tick=h/2;
    Expect(r>0 && r+tick<patch && leaves.size()==7680,"wind: invalid sphere or leaf count");
    const auto trace=TraceGrid::Detail::BuildTraces(leaves,tick,2,{});
    std::set<TraceGrid::Point> store;
    unsigned fine=0,downstream=0;
    for(const auto& leaf:leaves) {
      bool inside=true;
      for(int i:leaf.lower) {
        Expect(i>=0 && i+leaf.width<=int(2*baseCells),"wind: leaf outside C16");
        inside=inside && i*tick>=centre-patch && (i+leaf.width)*tick<=centre+patch;
      }
      Expect(leaf.width==(inside?1:2),"wind: inconsistent fine contact store");
      if(!inside) continue;
      ++fine;
      for(unsigned c=0;c<8;++c)
        for(const auto& term:trace.at(TraceGrid::Corner(leaf,c))) store.insert(term.first);
    }
    for(const auto& leaf:leaves) if(leaf.width==2) {
      Vec low{},high{};
      for(int d=0;d<3;++d) {
        low[d]=leaf.lower[d]*tick-centre;
        high[d]=low[d]+h;
      }
      const auto region=CoarseRegions(low,high,patch,h);
      if(!region.combined()) continue;
      // One coarse spacing covers every centre incident on a regular
      // corner, also bounding a level-local magnetic gather. Reserve a
      // second spacing for the contact CIC support and its shared cells.
      // The chosen masks must need no trimming. Refuse a changed chart
      // before any owner transaction rather than change its exposure.
      for(int d=0;d<3;++d) {low[d]-=2*h; high[d]+=2*h;}
      Expect(!ClosedSphereCell(low,high,r),"wind: sphere support reaches an edit cell");
      for(unsigned c=0;c<8;++c) {
        const auto point=TraceGrid::Corner(leaf,c);
        const auto& row=trace.at(point);
        Expect(row.size()==1 && row.begin()->first==point && row.begin()->second==1. &&
               !store.count(point),"wind: contact master reaches an edit cell");
      }
      const auto& p=leaf.lower;
      allowed.set(p[0]/2+baseCells*(p[1]/2+baseCells*(p[2]/2)));
      downstream+=region.downstream;
    }
    Expect(fine==4096 && downstream==512 && allowed.count()==1632,
           "wind: incomplete sphere or intervention mask");
  }
  bool Allows(CellKey c) const {
    return !c.level && c.i<baseCells && c.j<baseCells && c.k<baseCells &&
           allowed.test(c.i+baseCells*(c.j+baseCells*c.k));
  }
};

// Copy only the changed cells for independent verification after owner
// commit. For each original preserve its physical phase point and expected
// stored weight, with zero denoting removal. No slot is dereferenced after
// deletion. Original order is the order in the owning species sublist
// before planning, not the planner's keyed permutation.
struct EditedCell {
  CellKey index;
  Vec low;
  double base;
  Work original;
  std::vector<double> expected;
  Count removed;
  EditedCell(CellView c,const CellPlan& plan)
      :index(c.cell),low(c.low),base(c.base),original(c.records,c.records+c.size),
       expected(c.size),removed(plan.edits.size()) {
    std::vector<bool> touched(c.size);
    for(std::size_t j=0;j<c.size;++j) {
      Expect(original[j].key==j+1,"wind: unexpected owner key");
      expected[j]=original[j].w;
    }
    for(const auto& e:plan.edits) {
      Expect(e.stage==Stage::Merge && e.inputs.size()==16 && e.outputs.size()==15,
             "wind: invalid charge-diagonal edit");
      for(std::size_t j=0;j<16;++j) {
        const auto i=e.inputs[j]-1;
        Expect(i<c.size && !touched[i] && !original[i].arrival,"wind: edited arrival or stale input");
        touched[i]=true;
        if(j==15) { expected[i]=0; continue; }
        const auto& r=e.outputs[j];
        Expect(r.species==original[i].species && !r.arrival && r.x==original[i].x && r.v==original[i].v,
               "wind: merge changed ion trajectory");
        expected[i]=(r.w/base)*base;
        Expect(expected[i]>0 && std::isfinite(expected[i]),"wind: invalid survivor weight");
      }
    }
  }
};

// Preserve the owner controller's planner and deterministic draw stream.
// A read-only OFF walk visits the same physical masks without drawing,
// shadow planning or editing. Trigger counts in OFF are counterfactual.
class Planner final: public OwnerPlanner {
  Policy policy;
  int ion;
  bool enabled;
  int lastIdleCount;
  BodyFreePlanner live;
  const SphereMask* sphere;
public:
  Layers layers{};
  std::vector<EditedCell> changed;
  Planner(const Policy& p,const SelectionContext& geometry,const OwnerRequest& request,
          Count seed,bool enable,const SphereMask* mask=nullptr)
    :policy(p),ion(geometry.ion),enabled(enable),lastIdleCount(BuildTarget(p,0,false).mergeMax),
     live(p,geometry,request,seed),sphere(mask) {}
  bool SupportsSphere(double radius) const {
    return enabled && sphere && sphere->radius==radius && SupportedPolicy(policy);
  }
  Count draws() const {return live.counts().draws;}
  void Census(unsigned i,const Vec& lo,const Vec& hi,Count total,Count eligible,Count removed=0) {
    Vec low{},high{};
    for(int d=0;d<3;++d) {
      low[d]=lo[d]-centre;
      high[d]=hi[d]-centre;
    }
    const auto area=CoarseRegions(low,high,patch,h);
    const bool selected=policy.scope==Scope::DownstreamCoarse ? area.downstream : area.combined();
    const bool triggered=selected && eligible>Count(lastIdleCount);
    Expect(eligible<=total && (!removed || (enabled && triggered)), "wind: invalid selection");
    if(!area.combined()) return;
    auto& l=layers.at(i+(area.downstream?0:baseCells));
    ++l[Cells];
    l[Before]+=total;
    l[After]+=total-removed;
    l[Arrivals]+=total-eligible;
    l[Selected]+=selected;
    l[Triggered]+=triggered;
    l[Idle]+=enabled && triggered && !removed;
    l[Active]+=removed!=0;
  }
  CellPlan operator()(CellView cell,int species) override {
    Expect(enabled,"wind: the OFF census cannot propose an edit");
    // Apply the setup mask before drawing a group. In particular a
    // body cell with many markers and a newly arrived ion stay inert.
    if(sphere && !sphere->Allows(cell.cell)) {
      CellPlan skip;
      for(std::size_t i=0;i<cell.size;++i) skip.before+=!cell.records[i].arrival;
      skip.afterHeavy=skip.afterSplit=skip.afterMerge=skip.before;
      return skip;
    }
    auto plan=live(cell,species);
    if(species!=ion || cell.cell.level) {
      Expect(plan.edits.empty(),"wind: merge outside coarse ions");
      return plan;
    }
    const unsigned ijk[]{cell.cell.i,cell.cell.j,cell.cell.k};
    for(int d=0;d<3;++d) {
      Expect(ijk[d]<baseCells && cell.low[d]==ijk[d]*h && cell.high[d]==cell.low[d]+h,
             "wind: requires coarse C16 cells on [0,4]^3");
    }
    Expect(plan.afterMerge+plan.edits.size()==plan.before,"wind: invalid merge census");
    Census(cell.cell.i,cell.low,cell.high,cell.size,plan.before,plan.edits.size());
    if(!plan.edits.empty()) changed.emplace_back(cell,plan);
    return plan;
  }
};

// The experiment preserves all eight trilinear charges, but even exact
// conservation of their sum alone would permit large local dipoles. Keep
// each corner separate. Delta is signed in solver weight units, before
// multiplying by +e and the physical weight unit. Electrons are unchanged.
// Use the same interval primitives as the disabled-history forecast on
// the STORED inputs. Unchanged terms cancel analytically, which avoids
// subtracting two large deposits. All changed cells lie at least two
// coarse spacings away from the patch. Each such corner maps to its
// regular lattice node, and adjacent owner contributions must be summed
// there before taking an absolute value or a maximum in the OFF comparison.
struct Moments {
  Charge::Corners delta{};
  std::array<Real,8> gross{};
  std::array<Real,3> diagonal{},scale{};
  void Add(const Record& old,double now,const Charge::Leaf& leaf) {
    if(now==old.w) return;
    Expect(!old.arrival && std::isfinite(now) && now>=0,"wind: invalid edited weight");
    leaf.Deposit(delta,old.x,Charge::Bound(now)-Charge::Bound(old.w));
    const Real sum=Real(now)+old.w,change=Real(now)-old.w;
    Real xi[3];
    for(int d=0;d<3;++d) {
      xi[d]=(Real(old.x[d])-leaf.low[d])/leaf.width;
      const Real v2=Real(old.v[d])*old.v[d];
      diagonal[d]+=change*v2;
      scale[d]+=sum*v2;
    }
    for(unsigned c=0;c<8;++c)
      gross[c]+=sum*(c&1?xi[0]:1-xi[0])*(c&2?xi[1]:1-xi[1])*(c&4?xi[2]:1-xi[2]);
  }
  static Real Relative(Real change,Real denom) {
    Expect(std::isfinite(change) && std::isfinite(denom) && denom>=0,"wind: nonfinite moment");
    if(!denom) {
      Expect(!change,"wind: nonzero moment on zero scale");
      return 0;
    }
    return std::abs(change)/denom;
  }
};

// Two independent clocks. The longest prefix is never reset after a
// cancellation. The second clock starts on the first push after 40 s.
// The extra storage screen bounds the size of a change consistent with
// rounding the weight, dividing by the local base and multiplying it back.
// Use gamma_3=3u/(1-3u), u=2^-53, times gross weights, separately from
// the much narrower directed arithmetic interval on the stored changes.
// This is an auxiliary diagnostic. It must never be added to the allowance
// in the independent, matched-OFF 10% continuity test.
struct Prefix {
  Charge::Corners sum{};
  std::array<Real,8> storage{};
  void Advance(const Moments& m,Real& peak,Real& excess) {
    constexpr Real u=std::numeric_limits<double>::epsilon()/2.L;
    constexpr Real gamma=3*u/(1-3*u);
    for(unsigned c=0;c<8;++c) {
      sum[c]+=m.delta[c];
      storage[c]=Charge::Bound::Up(storage[c]+gamma*m.gross[c]);
      peak=std::max(peak,std::abs(sum[c].x));
      excess=std::max(excess,sum[c].magnitude().lo-storage[c]);
    }
  }
};
struct Audit {
  Maxima maxima{};
  std::map<unsigned,std::array<Prefix,2>> byCell;
  void BeginStep() {
    // Preserve prefix peaks across all pushes, even when no cell merges.
    maxima[CornerRel]=maxima[DiagonalRel]=maxima[CornerAbs]=0;
  }
  void Advance(const Moments& m,CellKey key,Count push) {
    for(unsigned c=0;c<8;++c) {
      maxima[CornerAbs]=std::max(maxima[CornerAbs],std::abs(m.delta[c].x));
      maxima[CornerRel]=std::max(maxima[CornerRel],Moments::Relative(m.delta[c].x,m.gross[c]));
    }
    for(int d=0;d<3;++d)
      maxima[DiagonalRel]=std::max(maxima[DiagonalRel],Moments::Relative(m.diagonal[d],m.scale[d]));
    auto& history=byCell[key.i+baseCells*(key.j+baseCells*key.k)];
    history[0].Advance(m,maxima[Peak],maxima[Excess]);
    if(push>=lateBegin) history[1].Advance(m,maxima[LatePeak],maxima[LateExcess]);
  }
};
}
