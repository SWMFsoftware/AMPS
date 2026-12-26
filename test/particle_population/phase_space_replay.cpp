#include "population_phase_space.h"
#include "population_policy.h"

#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace Population=PIC::ParticlePopulation;
using namespace Population;

namespace {

struct Sample {
  Stage stage;
  std::uint64_t group,attempt,ordinal;
  double value;
};

class ReplayDraws final : public DrawSource, public PhaseSpaceTrace {
  std::vector<Sample> tape;
  const bool useReference;
  std::size_t cursor=0;
  KeyedDraws own;

  static const char* Label(PhaseSpaceSelection selection) {
    switch (selection) {
      case PhaseSpaceSelection::Candidates: return "candidates";
      case PhaseSpaceSelection::VelocityOrder: return "velocity_order";
      case PhaseSpaceSelection::VelocityPair: return "velocity_pair";
      case PhaseSpaceSelection::MergeBin: return "merge_bin";
      case PhaseSpaceSelection::AccurateOrder: return "accurate_order";
      case PhaseSpaceSelection::FastWeightOrder: return "fast_weight_order";
      case PhaseSpaceSelection::MergeGroup: return "merge_group";
    }
    throw std::runtime_error("unrecognized trace selection");
  }

public:
  ReplayDraws(std::vector<Sample> samples,bool useReference,CellKey cell,int species,Step step)
    : tape(std::move(samples)),useReference(useReference),own(61224,cell,species,step) {}

  double Uniform(Stage stage,std::uint64_t group,std::uint64_t attempt,std::uint64_t ordinal) override {
    if (!useReference) {
      const auto value=own.Uniform(stage,group,attempt,ordinal);
      if (stage!=Stage::Merge)
        std::cout << "draw " << static_cast<int>(stage) << ' ' << group << ' ' << ordinal << ' ' << value << '\n';
      return value;
    }
    if (cursor>=tape.size()) throw std::runtime_error("unexpected draw after end of tape");
    const auto& next=tape[cursor];
    if (stage!=next.stage || group!=next.group || attempt!=next.attempt || ordinal!=next.ordinal)
      throw std::runtime_error("draw key differs at tape index "+std::to_string(cursor));
    ++cursor;
    return next.value;
  }

  void Finish() override {
    if (useReference && cursor!=tape.size()) throw std::runtime_error("unconsumed reference draws");
  }

  void Selection(Stage stage,PhaseSpaceSelection selection,std::uint64_t group,
                 std::uint64_t attempt,const std::vector<RecordKey>& keys) override {
    std::cout << "select " << static_cast<int>(stage) << ' ' << Label(selection)
      << ' ' << group << ' ' << attempt;
    for (const auto key:keys) std::cout << ' ' << key;
    std::cout << '\n';
  }

  void SpatialClips(Stage stage,RecordKey key,unsigned mask) override {
    std::cout << "clip " << static_cast<int>(stage) << ' ' << key << ' ' << mask << '\n';
  }

  void VelocityBin(Stage stage,RecordKey key,const std::array<int,3>& bin,unsigned morton) override {
    std::cout << "velocity_bin " << static_cast<int>(stage) << ' ' << key;
    for (const auto index:bin) std::cout << ' ' << index;
    std::cout << ' ' << morton << '\n';
  }

  void MergeGrid(int bins,double width,const Vec& bulk,const Vec& minimum,const Vec& maximum) override {
    std::cout << "grid " << bins << ' ' << width;
    for (const auto& vector:{bulk,minimum,maximum})
      for (const auto component:vector) std::cout << ' ' << component;
    std::cout << '\n';
  }

  void MergeDecision(std::uint64_t bin,std::uint64_t attempt,const std::string& reason) override {
    std::cout << "decision " << bin << ' ' << attempt << ' ' << std::quoted(reason) << '\n';
  }

  std::size_t Consumed() const { return useReference ? cursor : own.count(); }
};

void Case(const std::string& name,bool reference) {
  Policy policy;
  policy.backend=Backend::PhaseSpace;
  policy.species=Species::Both;
  policy.scope=Scope::All;
  std::string action,algorithm,mapName;
  bool raised;
  int nominalAxis,species;
  std::uint64_t cycle;
  std::size_t particleCount,drawCount;
  double h;
  CellView cell;

  std::cin >> action >> algorithm >> mapName >> raised >> species >> particleCount >> nominalAxis
    >> cell.cell.level >> cell.cell.i >> cell.cell.j >> cell.cell.k >> policy.levelRatio
    >> policy.splitLimit >> policy.mergeLimit >> policy.maxWeightRatio >> policy.mergeOld
    >> policy.mergeNew >> policy.mergeTries >> policy.mergeRatioMax >> policy.mergeLight
    >> policy.lightRatioMax >> cycle >> h >> drawCount;

  policy.action=action=="merge" ? Action::MergeOnly : action=="both" ? Action::Both : Action::SplitOnly;
  policy.splitMethod=algorithm=="velocity" ? SplitMethod::Velocity : SplitMethod::Spatial;
  policy.mergeMethod=algorithm=="fast" ? MergeMethod::Fast : MergeMethod::Accurate;
  if (!policy.merging()) policy.mergeMethod=MergeMethod::Unset;
  if (policy.mergeMethod!=MergeMethod::Fast) {
    policy.mergeOld=policy.mergeNew=policy.mergeTries=0;
    policy.mergeRatioMax=0;
  }
  if (mapName!="level") policy.levelRatio=1.2;
  if (mapName=="constant") policy.targetPolicy=TargetPolicy::ConstantVolume;
  if (mapName=="presplit") policy.targetPolicy=TargetPolicy::Interface;
  policy.baseParticlesPerCell=nominalAxis*nominalAxis*nominalAxis;

  // An isolated weight-only call skips the count pass by construction.
  if (action=="weight") policy.splitLimit=std::numeric_limits<double>::min();
  const auto target=BuildTarget(policy,cell.cell.level,raised);

  // Physical domain starts at zero. This fixture uses the same normalized
  // Cartesian velocity units as its input and has no evolution in time.
  cell.referenceVelocityPerUnit=1;
  cell.low={h*cell.cell.i,h*cell.cell.j,h*cell.cell.k};
  for (unsigned d=0;d<3;++d) cell.high[d]=cell.low[d]+h;

  Work records(particleCount);
  for (auto& p:records) {
    std::cin >> p.key >> p.x[0] >> p.x[1] >> p.x[2] >> p.v[0] >> p.v[1] >> p.v[2] >> p.w;
    p.species=species;
  }
  std::vector<Sample> samples(drawCount);
  for (auto& sample:samples) {
    int stage;
    std::cin >> stage >> sample.group >> sample.attempt >> sample.ordinal >> sample.value;
    sample.stage=static_cast<Stage>(stage);
  }
  if (!std::cin) throw std::runtime_error("bad case input: "+name);
  cell.records=records.data();
  cell.size=records.size();
  const Step step{cycle,0,0,0};
  ReplayDraws draws(std::move(samples),reference,cell.cell,species,step);
  std::cout << "case " << name << '\n';
  const auto plan=Plan(policy,target,cell,species,step,draws,reference);
  for (const auto& edit:plan.edits) {
    std::cout << "edit " << static_cast<int>(edit.stage) << ' ' << edit.outputs.size();
    for (const auto key:edit.inputs) std::cout << ' ' << key;
    std::cout << '\n';
    for (const auto& p:edit.outputs) {
      std::cout << "output " << p.key;
      for (const auto x:p.x) std::cout << ' ' << x;
      for (const auto v:p.v) std::cout << ' ' << v;
      std::cout << ' ' << p.w << '\n';
    }
  }
  for (const auto& [reason,count]:plan.refusals)
    std::cout << "refusal " << std::quoted(reason) << ' ' << count << '\n';
  std::cout << "result " << plan.before << ' ' << plan.afterHeavy << ' ' << plan.afterSplit << ' '
    << plan.afterMerge << ' ' << draws.Consumed() << ' ' << std::quoted(plan.error) << '\n';
}

void Require(bool condition,const std::string& reason) {
  if (!condition) throw std::runtime_error(reason);
}

void Controls() {
  Policy policy;
  policy.backend=Backend::PhaseSpace;
  policy.action=Action::SplitOnly;
  policy.baseParticlesPerCell=8;
  const auto target=BuildTarget(policy,0,false);
  Record record{1,{.5,.5,.5},{2e-7,0,0},.7*3,0,false};
  CellView cell;
  cell.high={1,1,1};
  cell.base=3;
  cell.records=&record;
  cell.size=1;
  const auto apply=[&]() {
    KeyedDraws draws(61224,cell.cell,record.species,{});
    return Plan(policy,target,cell,record.species,{},draws);
  };
  const auto cold=apply();
  Require(cold.error.empty() && cold.edits.size()==1 &&
          cold.edits.front().outputs.front().x==record.x,"small-speed zero-offset branch");
  cell.referenceVelocityPerUnit=2;
  const auto moving=apply();
  Require(moving.error.empty() && moving.edits.size()==1,"converted velocity split");
  const auto& outputs=moving.edits.front().outputs;
  Require(outputs[0].x[0]<record.x[0] && outputs[1].x[0]>record.x[0],"reference velocity conversion");
  for (const auto& output:outputs) {
    Require(output.v==record.v,"spatial split changed stored velocity");
    Require(output.w==(record.w/2/cell.base)*cell.base,"weight correction storage");
  }

  // Adjacent binary64 position values near the upper face leave an
  // absolute 10^-10-cell shift below coordinate resolution.
  cell.low[0]=1e14;
  cell.high[0]=1e14+1;
  record.x[0]=std::nextafter(cell.high[0],cell.low[0]);
  const auto clipped=apply();
  Require(clipped.error.empty() && clipped.edits.size()==1,"large-coordinate split");
  for (const auto& output:clipped.edits.front().outputs)
    Require(output.x[0]<cell.high[0] && output.x[0]>cell.low[0],"rounded interior inset");

  record.w=1.5e-50*cell.base;
  const auto refused=apply();
  Require(refused.error.empty() && refused.edits.empty() && refused.afterSplit==1 &&
          refused.refusals.count("unrepresentable weight")==1,"unrepresentable daughters changed the plan");

  const std::vector<Draw> extra={{Stage::Split,0,0,0,0.5}};
  TapeDraws unexpected(extra);
  const auto unused=Plan(policy,target,cell,record.species,{},unexpected);
  Require(unused.error=="unused population draws" && unused.edits.empty(),"unused tape guard");
  std::cout << "5 phase-space controls passed\n";
}

} // namespace

int main(int argc,char** argv) {
  try {
    if (argc!=2) throw std::runtime_error("select reference or own draws");
    const std::string stream=argv[1];
    if (stream=="controls") {
      Controls();
      return 0;
    }
    if (stream!="reference" && stream!="own") throw std::runtime_error("unknown draw stream");
    std::cout << std::setprecision(17);
    std::string name;
    while (std::cin >> name) Case(name,stream=="reference");
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
