// One-pass population statistics on a saved production M0 state.
// This read-only adapter consumes the Stream D v1 observer files. Unlike
// the synthetic banks there is no remix, time evolution or edited inlet.
// Exclude arrivals only from selection. Their mass and velocity still
// enter the *full cell* pre/post moments and effective population.
#include "population_statistics.h"
#include "population_policy.h"
#include "population_weights.h"
#include <chrono>
#include <fstream>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <tuple>
#include <unordered_set>
#include <set>

using namespace PIC::ParticlePopulation;
using namespace PIC::ParticlePopulation::Statistics;

namespace {
void require(bool ok,const std::string& detail) {
  if(!ok) throw std::runtime_error(detail);
}

using Fields=std::map<std::string,std::string>;
std::vector<Fields> table(const std::string& name) {
  std::ifstream input(name);
  std::string line;
  require(bool(std::getline(input,line)),"missing table "+name);
  std::istringstream header(line);
  std::vector<std::string> fields;
  for(std::string s; std::getline(header,s,'\t');) fields.push_back(s);
  std::vector<Fields> values;
  while(std::getline(input,line)) {
    std::istringstream row(line);
    Fields data;
    std::string v;
    for(const auto& key:fields)
      require(bool(std::getline(row,v,'\t')) && data.emplace(key,v).second,"bad column "+key);
    require(!std::getline(row,v,'\t'),"trailing table contents");
    values.push_back(std::move(data));
  }
  require(input.eof(),"invalid table read");
  return values;
}

struct Saved {
  double x[3],v[3],weight;
  std::uint64_t slot,cell;
  std::uint32_t species,arrival;
};
static_assert(sizeof(Saved)==80 && offsetof(Saved,slot)==56 && offsetof(Saved,species)==72,
              "nonportable observer record layout");
struct Cell {
  CellView box;
  Work records[2];
  std::array<double,2> base;
  std::array<int,2> speciesId;
  bool downstream,lateral,excluded,veto,upstream,wake;
};

unsigned bit(const Fields& row,const std::string& key) {
  const auto& val=row.at(key);
  require(val=="0" || val=="1","invalid bit "+key);
  return val=="1";
}

Policy policy(int species,const std::string& method) {
  Policy p;
  p.species=species==1?Species::Ions:Species::Electrons;
  p.scope=Scope::DownstreamLateralCoarse;
  p.baseParticlesPerCell=27;
  if(method=="local") return p;
  p.backend=Backend::PhaseSpace;
  if(method=="charge") p.mergeMethod=MergeMethod::Charge;
  else if(method=="diagonal") p.mergeMethod=MergeMethod::ChargeDiagonal;
  else p.mergeMethod=MergeMethod::Fast;
  p.mergeOld=16; p.mergeNew=method=="fast" ? 10 : 15; p.mergeTries=3; p.mergeRatioMax=4.;
  return p;
}

// Export only the first possible body-free intervention. Deaths are
// represented by omission, never by a zero weight in the output. The
// replacement weight is keyed by the solver marker identity, independent
// of local list order or a coincident position.
using WeightEdits=std::map<RecordKey,double>;
using Clock=std::chrono::steady_clock;
struct PlanCost {
  Clock::duration duration{};
  std::size_t calls=0,removed=0;
};
using Costs=std::map<std::tuple<std::string,int,bool>,PlanCost>;

void shadow(const Cell& cell,int species,int rank,int push,std::uint64_t seed,
            const std::vector<std::string>& methods,const std::string& exportMethod,
            WeightEdits* exportWeights,Costs* costs) {
  // Derive region membership from the frozen mask before inspecting the
  // count. Inactive regions remain in the denominator. Feeder and wake
  // rows are unmodified geographical controls, not extra action scopes.
  auto box=cell.box;
  const Work& old=cell.records[species];
  box.base=cell.base[species]; box.records=old.data(); box.size=old.size();
  const bool eligible=(cell.downstream||cell.lateral) && !cell.excluded &&
                      !(species==0 && cell.veto);
  // The observer names species by output order. Selection and random
  // streams must use the compiled AMPS ID, which need not equal that
  // order. Keep the output species column in the observer convention.
  const int ownerSpecies=cell.speciesId.at(species);
  const auto before=measure(box);
  const auto arrivals=std::count_if(old.begin(),old.end(),[](const Record& r){return r.arrival;});
  for(const auto& method:methods) {
    const Policy p=policy(species,method);
    const auto target=BuildTarget(p,box.cell.level,false);
    const auto step=Step{std::uint64_t(push)};
    KeyedDraws draws(seed,box.cell,ownerSpecies,step);
    CellPlan plan;
    if(eligible) {
      // Compare costs only on identical triggered cells. Include the
      // complete production planner, excluding target and draw setup,
      // statistics, tuple application, I/O and the timing aggregation.
      const bool timed=costs && old.size()-arrivals>std::size_t(target.mergeMax);
      const auto start=timed ? Clock::now() : Clock::time_point{};
      plan=Plan(p,target,box,ownerSpecies,step,draws);
      if(timed) {
        const auto duration=Clock::now()-start;
        auto& cost=(*costs)[{method,species,cell.downstream}];
        cost.duration+=duration;
        ++cost.calls;
        cost.removed+=plan.before-plan.afterMerge;
      }
      require(plan.error.empty() && std::size_t(plan.before+arrivals)==old.size(),"eligibility");
    }
    Work result;
    auto after=before;
    if(!plan.edits.empty()) {
      std::map<RecordKey,Record> live;
      for(const auto& r:old) require(live.emplace(r.key,r).second,"duplicate key");
      for(const auto& e:plan.edits) {
        require(e.stage==Stage::Merge && e.inputs.size()>e.outputs.size(),"invalid edit kind");
        if(exportWeights && species==1 && cell.downstream && method==exportMethod) {
          for(std::size_t j=0;j<e.inputs.size();++j) {
            const auto id=e.inputs[j];
            const auto& original=live.at(id);
            double weight=0;
            if(j<e.outputs.size()) {
              const auto& post=e.outputs[j];
              require(post.x==original.x && post.v==original.v && post.w>0,
                      "response export requires unmoved survivors");
              weight=post.w;
            }
            require(exportWeights->emplace(id,weight).second,"overlapping response edits");
          }
        }
        for(const auto id:e.inputs)
          require(!live.at(id).arrival && live.erase(id)==1,"protected or stale input");
        for(const auto& r:e.outputs)
          require(!r.arrival && r.species==ownerSpecies && live.emplace(r.key,r).second,"invalid output");
      }
      for(const auto& pair:live) result.push_back(pair.second);
      require(result.size()==plan.afterMerge+arrivals,"post census");
      box.records=result.data(); box.size=result.size();
      after=measure(box);
      box.records=old.data(); box.size=old.size();
      require(std::abs(before.W-after.W)<=2.e-13L*before.W,"represented-weight change");
    }
    std::cout<<push<<'\t'<<rank<<'\t'<<box.cell.level<<'\t'<<box.cell.i<<'\t'<<box.cell.j
             <<'\t'<<box.cell.k<<'\t'<<species<<'\t'<<method<<'\t'<<cell.downstream<<'\t'<<cell.lateral
             <<'\t'<<cell.upstream<<'\t'<<cell.wake<<'\t'<<cell.excluded<<'\t'<<cell.veto
             <<'\t'<<eligible<<'\t'<<arrivals<<'\t'<<before.count<<'\t'<<after.count<<'\t'<<before.W
             <<'\t'<<before.effective()<<'\t'<<after.effective()<<'\t'<<relativeChange(before,after)
             <<'\t'<<draws.count()<<'\t';
    for(const auto& [why,n]:plan.refusals) std::cout<<why<<':'<<n<<';';
    for(const auto* m:{&before,static_cast<const Moments*>(&after)}) {
      for(unsigned d:{1,2,4,7}) std::cout<<'\t'<<m->response(d);
      for(int a:{0,4,8,1,2,5}) std::cout<<'\t'<<m->covariance[a/3][a%3];
    }
    std::cout<<'\n';
  }
}

void run(const std::string& path,int push,std::array<int,2> speciesId,const std::string& candidate) {
  std::uint16_t one=1;
  require(*reinterpret_cast<unsigned char*>(&one)==1 && std::numeric_limits<double>::is_iec559,
          "little-endian binary64 required");
  const auto config=table(path+"/population_config_v1-r0.tsv").at(0);
  std::vector<std::string> methods{"fast","local"};
  if(!candidate.empty()) methods.push_back(candidate);
  const auto* exportDir=std::getenv("POPULATION_RESPONSE_EXPORT");
  const auto* selectedExport=std::getenv("POPULATION_RESPONSE_EXPORT_METHOD");
  const std::string exportMethod=selectedExport ? selectedExport : "fast";
  require(exportMethod=="fast" || (!candidate.empty() && exportMethod==candidate),
          "unavailable response export method");
  if(exportDir) {
    require(!bit(config,"body") && push>0,"response export requires transported body-free state");
    require(std::filesystem::create_directory(exportDir),"response export requires a new directory");
  }
  const int ranks=std::stoi(config.at("ranks")), n=std::stoi(config.at("base_cells"));
  const auto seed=std::stoull(config.at("seed"));
  const double patch=std::stod(config.at("patch_half")), radius=std::stod(config.at("radius"));
  require(n>0 && ranks>0 && push>=0 && push<=std::stoi(config.at("steps")) &&
          patch>0 && radius>0 && config.at("marker_bytes")=="80","missing mixed-mesh configuration");
  if(config.count("species_e") || config.count("species_i")) {
    const std::array<int,2> stored{std::stoi(config.at("species_e")),std::stoi(config.at("species_i"))};
    if(speciesId[0]>=0) require(stored==speciesId,"species mapping mismatch");
    speciesId=stored;
  }
  require(speciesId[0]>=0 && speciesId[1]>=0 && speciesId[0]!=speciesId[1],"missing species mapping");
  const double h=4./n;
  Costs costs;
  const bool reportCost=std::getenv("POPULATION_SHADOW_TIMING")!=nullptr;
  std::set<std::array<unsigned,4>> leaves;
  std::unordered_set<std::uint64_t> identities;
  std::cout<<"step\trank\tlevel\ti\tj\tk\tspecies\tmethod\tdownstream\tlateral\tupstream\twake"
           <<"\tprotected\telectron_veto\teligible\tarrivals\tbefore\tafter\tweight\tneff0\tneff1"
           <<"\tG\tdraws\trefusals";
  for(const auto* label:{"old","post"}) for(const auto* field:{"x","y","z","xyz","xx","yy","zz","xy","xz","yz"})
    std::cout<<'\t'<<label<<'_'<<field;
  std::cout<<'\n'<<std::setprecision(16);
  for(int rank=0;rank<ranks;++rank) {
    const auto stem="-r"+std::to_string(rank), suffix=stem+"-s"+std::to_string(push);
    auto cfg=table(path+"/population_config_v1"+stem+".tsv");
    require(cfg.size()==1 && std::stoi(cfg[0].at("rank"))==rank,"missing rank");
    cfg[0]["rank"]="0";
    require(cfg[0]==config,"rank configuration mismatch");
    std::vector<Cell> cells;
    for(const auto& row:table(path+"/population_cells_v1"+suffix+".tsv")) {
      Cell c{};
      c.speciesId=speciesId;
      require(std::stoull(row.at("cell"))==cells.size(),"cell order");
      const double width=std::stod(row.at("h"));
      require(width==h || width==h/2,"spacing");
      auto& b=c.box;
      b.low={std::stod(row.at("x0")),std::stod(row.at("y0")),std::stod(row.at("z0"))};
      unsigned index[3]{};
      double centre[3]{};
      for(int d=0;d<3;++d) {
        b.high[d]=b.low[d]+width;
        require(b.low[d]>=0 && b.high[d]<=4,"cell bounds");
        index[d]=unsigned(std::llround(b.low[d]/width));
        require(index[d]*width==b.low[d],"lattice index");
        centre[d]=(b.low[d]+width/2-2)/radius;
      }
      b.cell={unsigned(width!=h),index[0],index[1],index[2]};
      require(leaves.insert({b.cell.level,b.cell.i,b.cell.j,b.cell.k}).second,"duplicate leaf");
      b.numberUnit=std::stod(config.at("marker_weight_unit"));
      b.volumeM3=std::pow(width*std::stod(config.at("length_m")),3);
      c.base={std::stod(row.at("base_e")),std::stod(row.at("base_i"))};
      c.downstream=bit(row,"downstream"); c.lateral=bit(row,"lateral");
      c.excluded=bit(row,"protected");
      c.veto=bit(row,"imposed_veto")||bit(row,"local_veto");
      const double r=std::hypot(centre[1],centre[2]);
      c.upstream=centre[0]>2 && centre[0]<3.5 && r<1.25;
      c.wake=centre[0]>-3 && centre[0]<-1.5 && r<.75;
      cells.push_back(c);
    }
    std::ifstream markers(path+"/population_particles_v1"+suffix+".bin",std::ios::binary),
                  ids(path+"/population_ids_v1"+suffix+".bin",std::ios::binary);
    require(bool(markers) && bool(ids),"missing binary data");
    std::array<std::uint64_t,2> counts{},arrivals{};
    std::array<long double,2> weights{};
    std::unordered_set<std::uint64_t> slots;
    Saved raw;
    while(markers.read(reinterpret_cast<char*>(&raw),sizeof raw)) {
      Record r;
      ids.read(reinterpret_cast<char*>(&r.key),sizeof r.key);
      require(ids && r.key && identities.insert(r.key).second && slots.insert(raw.slot).second &&
              raw.species<2 && raw.arrival<2 && raw.cell<cells.size(),"invalid v1 marker identity");
      std::copy_n(raw.x,3,r.x.begin()); std::copy_n(raw.v,3,r.v.begin());
      r.w=raw.weight; r.species=speciesId.at(raw.species); r.arrival=raw.arrival;
      cells[raw.cell].records[raw.species].push_back(r);
      ++counts[raw.species]; arrivals[raw.species]+=r.arrival; weights[raw.species]+=r.w;
    }
    require(markers.eof() && !markers.gcount() && ids.peek()==EOF,"truncated v1 record");
    std::set<int> unique;
    for(const auto& row:table(path+"/population_balance_v1"+stem+".tsv")) if(std::stoi(row.at("step"))==push) {
      const int s=std::stoi(row.at("species"));
      require((s==0 || s==1) && unique.insert(s).second && std::stoull(row.at("count"))==counts[s] &&
              std::stoull(row.at("arrivals"))==arrivals[s] && std::stoull(row.at("cells"))==cells.size() &&
              std::abs(std::stold(row.at("weight"))-weights[s])<=2.e-13L*weights[s],"observer aggregate");
    }
    require(unique.size()==2,"missing species");
    WeightEdits edits;
    for(const auto& cell:cells) for(int s:{0,1})
      shadow(cell,s,rank,push,seed,methods,exportMethod,exportDir ? &edits : nullptr,
             reportCost ? &costs : nullptr);
    if(exportDir) {
      // Replay the original stream in order for an independent field
      // oracle. Preserve its decomposition, AMPS slots, positions, saved
      // velocities and arrival flags. These files are *only* a numerical
      // deposition input. They are not a committable solver checkpoint.
      markers.clear(); markers.seekg(0);
      ids.clear(); ids.seekg(0);
      const auto base=std::string(exportDir)+"/population_";
      std::ofstream output(base+"particles_v1"+suffix+".bin",std::ios::binary);
      std::ofstream names(base+"ids_v1"+suffix+".bin",std::ios::binary);
      std::size_t visited=0;
      while(markers.read(reinterpret_cast<char*>(&raw),sizeof raw)) {
        RecordKey id;
        ids.read(reinterpret_cast<char*>(&id),sizeof id);
        require(bool(ids),"missing export identity");
        ++visited;
        const auto edit=edits.find(id);
        if(edit!=edits.end()) {
          require(raw.species==1 && !raw.arrival && cells[raw.cell].downstream &&
                  !cells[raw.cell].excluded,"ineligible response export");
          raw.weight=edit->second;
          edits.erase(edit);
          if(!raw.weight) continue;
        }
        output.write(reinterpret_cast<const char*>(&raw),sizeof raw);
        names.write(reinterpret_cast<const char*>(&id),sizeof id);
      }
      output.close();
      names.close();
      require(visited==slots.size() && edits.empty() && output && names,"incomplete response export");
    }
  }
  // Count both levels from the physical patch. No covered parent is
  // allowed to appear in the measurements a second time.
  const auto k=std::llround(2*patch/h);
  require(k*h==2*patch && leaves.size()==std::size_t(1LL*n*n*n+7*k*k*k),"missing physical leaves");
  for(const auto& leaf:leaves) {
    const auto width=h/(leaf[0]+1);
    const auto inside=[&](unsigned d) {return std::abs((leaf[d]+.5)*width-2)<patch;};
    require((inside(1)&&inside(2)&&inside(3))==bool(leaf[0]),"wrong leaf level");
  }
  if(reportCost) {
    std::cerr<<"method\tspecies\tregion\tcalls\tremoved\tplan_ns\n";
    for(const auto& [key,cost]:costs) {
      const auto& [method,species,downstream]=key;
      std::cerr<<method<<'\t'<<species<<'\t'<<(downstream ? "downstream" : "lateral_only")
               <<'\t'<<cost.calls<<'\t'<<cost.removed<<'\t'
               <<std::chrono::duration_cast<std::chrono::nanoseconds>(cost.duration).count()<<'\n';
    }
  }
}
} // namespace
int main(int argc,char** argv) {
  try {
    std::string candidate;
    if(argc>3) {
      const std::string mode=argv[argc-1];
      if(mode=="--charge" || mode=="--diagonal") {
        candidate=mode.substr(2);
        --argc;
      }
    }
    require(argc==3 || argc==5,
            "usage: ensemble_shadow observer-directory step [AMPS-e-id AMPS-i-id] [--charge|--diagonal]");
    std::array<int,2> ids{-1,-1};
    if(argc==5) ids={std::stoi(argv[3]),std::stoi(argv[4])};
    run(argv[1],std::stoi(argv[2]),ids,candidate);
    require(std::cout.good(),"output failure");
  } catch(const std::exception& e) {
    std::cerr<<"ERROR "<<e.what()<<'\n';
    return 1;
  }
}
