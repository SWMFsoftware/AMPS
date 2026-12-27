// Long-window adapter for the same Phase 3 replay, including its tape parser,
// recorded-velocity midpoint check, production planner and interval policy.
#define main phase3_charge_replay_main
#include "charge_replay.cpp"
#undef main

#include <chrono>

namespace {
constexpr int longSteps=600;
constexpr int lateStart=401;
constexpr std::array<const char*,5> regions{"all","downstream","lateral","other-coarse","fine"};

struct Witness {
  std::size_t site=0;
  C::Excursion p{},d{};
  C::Comparison score{};
  Real pAbs=0,dAbs=0;
};

struct Audit {
  std::vector<Real> finiteRatios;
  std::size_t count=0,within=0,excess=0,unresolved=0,zero=0,zeroExcess=0,over=0,exposed=0;
  Witness worst{},largest{};
  void Add(const Witness& w) {
    if(!count || w.score.required>worst.score.required) worst=w;
    if(!count || w.p.peak.x>largest.p.peak.x) largest=w;
    ++count;
    within+=w.score.outcome==C::Outcome::Within;
    excess+=w.score.outcome==C::Outcome::Excess;
    unresolved+=w.score.outcome==C::Outcome::Unresolved;
    exposed+=w.p.peak.x>w.p.peak.error();
    if(w.d.peak.x) {
      finiteRatios.push_back(w.score.required);
      over+=w.score.required>.10L;
    } else {
      ++zero;
      zeroExcess+=w.score.outcome==C::Outcome::Excess;
    }
  }
  void Write(std::ostream& out) {
    std::sort(finiteRatios.begin(),finiteRatios.end());
    out<<count<<'\t'<<within<<'\t'<<excess<<'\t'<<unresolved<<'\t'<<exposed<<'\t'
       <<finiteRatios.size()<<'\t'<<zero<<'\t'<<zeroExcess<<'\t'<<over;
    for(unsigned percent:{50,95,99,100}) {
      const auto n=finiteRatios.size();
      out<<'\t'<<(n ? finiteRatios[(n*percent+99)/100-1] : std::numeric_limits<Real>::quiet_NaN());
    }
    out<<'\t'<<(finiteRatios.empty() ? std::numeric_limits<Real>::quiet_NaN() : Real(over)/finiteRatios.size());
    for(const auto* w:{&worst,&largest}) {
      const auto budget=w->d.peak.divided(10);
      out<<'\t'<<w->site<<'\t'<<w->score.required<<'\t'<<w->p.master<<'\t'<<w->p.push
         <<'\t'<<w->p.peak.x<<'\t'<<w->p.peak.lo<<'\t'<<w->p.peak.hi<<'\t'<<w->pAbs
         <<'\t'<<w->d.master<<'\t'<<w->d.push<<'\t'<<w->d.peak.x<<'\t'<<w->d.peak.lo
         <<'\t'<<w->d.peak.hi<<'\t'<<w->dAbs<<'\t'<<w->score.u<<'\t'<<budget.lo<<'\t'<<budget.hi;
    }
    out<<'\n';
  }
};

std::vector<std::size_t> Regions(const Replay& replay) {
  std::vector<std::size_t> result;
  for(const auto& cell:replay.mesh.cells) {
    const auto& leaf=cell.leaf;
    if(leaf.width!=4./replay.cfg.base) {
      result.push_back(4);
      continue;
    }
    Vec low{},high{};
    for(int d=0;d<3;++d) {
      low[d]=leaf.low[d]-2.;
      high[d]=low[d]+leaf.width;
    }
    const auto location=PP::CoarseRegions(low,high,replay.cfg.patch,leaf.width);
    result.push_back(location.downstream?1:location.lateral?2:3);
  }
  return result;
}

void WriteWindowsHeader(std::ostream& out) {
  out<<"family\tfirst\tlast\ttrial\tchannel\tsite_kind\tregion\tsites\twithin\texcess\tunresolved\texposed"
        "\tpositive_D\tzero_D\tzero_D_excess\tover_0.10\tq50\tq95\tq99\tq100\tfraction_over_0.10";
  for(const auto* label:{"ratio_","peak_"}) {
    for(const auto* field:{"site","lower_ratio","P_master","P_step","P_C","P_lo_C","P_hi_C","P_abs_C",
                            "D_master","D_step","D_C","D_lo_C","D_hi_C","D_abs_C","u_C","budget_lo_C","budget_hi_C"})
      out<<'\t'<<label<<field;
  }
  out<<'\n';
}

void ScoreWindow(const char* family,int last,const Replay& replay,const Window& window,
                 const std::vector<std::size_t>& region,std::ostream& out) {
  const auto& baseline=window.off;
  std::vector<C::Excursion> leafD(replay.mesh.cells.size());
  for(unsigned s=0;s<3;++s) {
    for(std::size_t leaf=0;leaf<leafD.size();++leaf)
      leafD[leaf]=baseline.Maximum(replay.mesh.cells[leaf].support,s);
    for(std::size_t t=0;t<window.edits.size();++t) {
      const auto& change=window.edits[t];
      const auto& trial=replay.trials[t];
      auto record=[&](std::size_t i,C::Excursion p,C::Excursion d) {
        if(s==0) Require(p.peak.zero(),"electron charge changed in ion-only replay");
        return Witness{i,p,d,C::Forecast(p.peak,d.peak),change.At(p.master,s).absoluteSum.x,
                       baseline.At(d.master,s).absoluteSum.x};
      };
      auto write=[&](Audit& audit,const char* kind,const char* area) {
        Require(audit.count>0,"empty scoring region");
        out<<family<<'\t'<<window.first<<'\t'<<last<<'\t'<<trial.name<<'\t'<<s<<'\t'<<kind<<'\t'<<area<<'\t';
        audit.Write(out);
      };
      Audit master;
      for(std::size_t i=0;i<replay.mesh.masters;++i)
        master.Add(record(i,change.At(i,s).largest,baseline.At(i,s).largest));
      write(master,"master","all");
      std::array<Audit,regions.size()> leaf;
      for(std::size_t i=0;i<leafD.size();++i) {
        const auto w=record(i,change.Maximum(replay.mesh.cells[i].support,s),leafD[i]);
        leaf[0].Add(w);
        leaf[region[i]].Add(w);
      }
      for(std::size_t i=0;i<leaf.size();++i) write(leaf[i],"leaf",regions[i]);
    }
  }
}

void ScoreLong(const fs::path& input,const fs::path& output,bool fixture) {
  Replay replay(input,PP::MergeMethod::ChargeDiagonal);
  const int last=replay.cfg.steps;
  const int late=fixture?2:lateStart;
  Require(last==(fixture?3:longSteps) && replay.cfg.ranks==4 && replay.cfg.base==16 &&
          replay.cfg.patch==1. && replay.cfg.stepSeconds==.1 && replay.mesh.cells.size()==7680 &&
          replay.mesh.masters==7945,"unexpected Phase 4 tape mesh, steps, ranks or clock");
  Require(fs::create_directories(output),"output already exists");
  auto windows=Output(output/"charge-windows.tsv");
  auto series=Output(output/"charge-steps.tsv");
  auto activity=Output(output/"charge-activity.tsv");
  auto summary=Output(output/"charge-summary.tsv");
  WriteWindowsHeader(windows);
  series<<"step\ttrial\tmarkers_OFF\tions\teligible_cells\tattempts\taccepted_groups\tremoved"
          "\tdraws\trefusals\tarrivals\tsuppressed_hits\tsuppressed_exits\tion_weight_norm"
          "\tD_step_max_signed_C\tP_step_max_signed_C\tmax_midpoint_disagreement\n";
  activity<<"step\ttrial\tleaf\tions_OFF\tarrivals\tattempts\taccepted_groups\tremoved\tdraws\trefusals\n";
  summary<<"start\ttrial\tchannel\tmax_P_C\tmax_D_C\tpositive_D\tzero_D\tzero_D_excess"
           "\tq50\tq95\tq99\tmax_ratio\tfraction_over_0.10\texcess_cells\tunresolved_cells\n";
  const auto region=Regions(replay);
  Window fromLaunch(1,replay),fromLate(late,replay);
  const auto start=std::chrono::steady_clock::now();
  replay.Advance(0,&activity);
  for(int step=1;step<=last;++step) {
    replay.Advance(step,&activity);
    const Real d=MaxSingle(replay.defect);
    for(const auto& trial:replay.trials) {
      const auto& c=trial.counts;
      series<<step<<'\t'<<trial.name<<'\t'<<replay.baseline.count()<<'\t'<<c.ions<<'\t'<<c.selected
            <<'\t'<<c.attempts<<'\t'<<c.groups<<'\t'<<c.removed<<'\t'<<c.draws<<'\t'<<c.refusals
            <<'\t'<<c.arrivals<<'\t'<<c.deadHits<<'\t'<<c.deadExits<<'\t'<<c.weight<<'\t'<<d<<'\t'
            <<MaxSingle(trial.jump)<<'\t'<<replay.worstMidpoint<<'\n';
    }
    Window single(step,replay);
    single.Advance(step,replay);
    fromLaunch.Advance(step,replay);
    fromLate.Advance(step,replay);
    ScoreWindow("single",step,replay,single,region,windows);
    ScoreWindow("launch-prefix",step,replay,fromLaunch,region,windows);
    if(step>=late) ScoreWindow("late-prefix",step,replay,fromLate,region,windows);
    series.flush();
    windows.flush();
    if(step==1 || step%10==0 || step==last) {
      const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
      std::cout<<"REPLAY_PROGRESS push="<<step<<" of="<<last<<" elapsed_s="<<elapsed<<std::endl;
    }
  }
  fromLaunch.Emit(replay,output,summary);
  fromLate.Emit(replay,output,summary);
  windows.close();
  summary.close();
  series.close();
  activity.close();
  std::cout<<"REPLAY_COMPLETE method="<<replay.cfg.method<<" ranks="<<replay.cfg.ranks
           <<" seed="<<replay.cfg.seed<<" body="<<(replay.cfg.radius>0)<<" pushes="<<last
           <<" leaves="<<replay.mesh.cells.size()<<" masters="<<replay.mesh.masters<<" events="<<replay.events
           <<" max_midpoint_error="<<replay.worstMidpoint<<" allocation=PROVISIONAL merge=diagonal\n";
}
} // namespace

int main(int argc,char** argv) {
  try {
    Require(argc==3 || (argc==4 && std::string(argv[3])=="--short-fixture"),
            "usage: phase4_charge_replay INPUT NEW_OUTPUT [--short-fixture]");
    ScoreLong(argv[1],argv[2],argc==4);
    return 0;
  } catch(const Missing& e) {std::cerr<<"SKIPPED "<<e.what()<<'\n';return 77;}
    catch(const std::domain_error& e) {std::cerr<<"FAIL "<<e.what()<<'\n';return 1;}
    catch(const std::exception& e) {std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}
}
