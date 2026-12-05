#include "sep_finite_wave_a5_split_validation.h"
#include "sep_finite_wave_a5_split_assets.h"
#include "../test/sep_a5_split_probe.h"
#include "src/general/input/amps_input_digest.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace SEP { namespace Testing {
namespace {
void Check(bool cond,const std::string& why) { if(!cond) throw std::runtime_error(why); }

struct SplitReference {
  long double omega,stopped;
  std::map<std::pair<std::string,int>,std::pair<long double,long double>> histories;
  std::map<std::pair<std::string,std::string>,std::vector<std::pair<long double,long double>>> trees;
};

SplitReference Read(const std::string& root) {
  for (const auto& asset:FWE28Assets::Files) {
    std::ifstream fs(root+"/"+asset.name,std::ios::binary);
    const std::string bytes((std::istreambuf_iterator<char>(fs)),{});
    Check(fs.is_open()&&!fs.bad()&&AMPS::InputDigest::Sha256Hex(bytes)==asset.sha256,
          std::string("missing/stale FWE28 asset ")+asset.name);
  }
  std::ifstream in(root+"/validation/physics/a5_reference/FWE28.limits");
  std::string s,c,extra;
  SplitReference r{};
  in>>s>>r.omega>>r.stopped;
  Check(s=="A5-FWE28-v1"&&r.omega>0&&r.stopped>0&&r.stopped<1,"invalid S1 limits");
  for (auto name:{"Strang-exact","Strang-donor","Lie-exact","Lie-donor"}) for(int n:{8,16,32,64,128}) {
    int level;
    long double w,stop;
    Check(static_cast<bool>(in>>s>>level>>w>>stop)&&s==name&&level==n,"wrong S1 table order");
    r.histories[{name,n}]={w,stop};
  }
  for(auto family:{"G4","G4-2"}) for(auto scheme:{"strang","lie","start"}) for(int n:{4,8,16}) {
    int level;
    long double noEvent,partialWave;
    Check(static_cast<bool>(in>>c>>s>>level>>noEvent>>partialWave)&&c==family&&s==scheme&&level==n,
          "wrong tree functional or resolution");
    r.trees[{c,s}].push_back({noEvent,partialWave});
  }
  Check(!(in>>extra),"trailing FWE28 numeric limits");
  return r;
}

Result Run() {
#ifdef SRCSEP_FWE_A5_SOURCE_DIR
  const std::string root=SRCSEP_FWE_A5_SOURCE_DIR;
#else
  const std::string root="srcSEP";
#endif
  Result result;
  result.id="FWE28";
  const auto dir=GetExecutionContext().artifactDirectory;
  const auto source=root+"/validation/physics/a5_reference/";
  SplitReference ref;
  try {Check(!dir.empty(),"missing rank-local artifact directory"); ref=Read(root);}
  catch(const std::exception& ex){result.status=Status::Error;result.message=ex.what();return result;}
  try {
    const auto raw=dir+"/FWE28-rows.csv", errors=dir+"/FWE28-errors.csv", trees=dir+"/FWE28-trees.csv";
    const auto rows=RunA5SplitProbe(source+"W1.inputs",source+"FWE28.population",raw);
    std::ofstream out(errors),orders(trees);
    out.exceptions(std::ios::failbit|std::ios::badbit);orders.exceptions(std::ios::failbit|std::ios::badbit);
    out<<std::setprecision(std::numeric_limits<long double>::max_digits10)
       <<"scheme,steps,omega_error,stopped_error,omega_order,stopped_order\n";
    orders<<std::setprecision(std::numeric_limits<long double>::max_digits10)
          <<"fixture,scheme,no_event_order,truncated_wave_order\n";
    std::map<std::string,std::pair<long double,long double>> previous;
    long double maxCfl=0;
    for(const auto& row:rows) {
      const auto limits=ref.histories.at({row.scheme,row.steps});
      Check(std::fabs(row.omega-limits.first)<5e-12L&&std::fabs(row.stopped-limits.second)<5e-12L,
            "S1 production-rate/transport split disagrees with independent history");
      const bool strang=row.scheme.find("Strang")==0,donor=row.scheme.find("donor")!=std::string::npos;
      const unsigned stages=(strang?2:1)*row.steps;
      Check(row.donorCalls==(donor?stages:0)&& (donor?row.maximumDonorFraction>0:row.maximumDonorFraction==0)
            &&row.maximumDonorFraction<=1,"invalid S1 donor call count or CFL");
      maxCfl=std::max(maxCfl,static_cast<long double>(row.maximumDonorFraction));
      const long double ew=row.omega-ref.omega,es=row.stopped-ref.stopped;
      out<<row.scheme<<','<<row.steps<<','<<ew<<','<<es<<',';
      if(row.steps>8) {
        auto old=previous.at(row.scheme);
        const auto pw=std::log2(std::fabs(old.first/ew)),ps=std::log2(std::fabs(old.second/es));
        out<<pw<<','<<ps;
        if(row.scheme=="Strang-exact")Check(1.99L<=pw&&pw<=2.01L&&1.99L<=ps&&ps<=2.01L,"exact Strang order");
        if(row.scheme=="Strang-donor")Check(1<=pw&&pw<=1.04L&&.75L<=ps&&ps<=.98L,"native donor order");
        if(row.scheme=="Lie-exact")Check(.96L<=pw&&pw<=1,"Lie K14 control failed to show first order");
      } else out<<',';
      out<<'\n';previous[row.scheme]={ew,es};
      if(row.steps==128&&row.scheme=="Strang-exact")Check(std::fabs(ew)<=5.6e-7L&&std::fabs(es)<=8.1e-7L,"finest exact error");
      if(row.steps==128&&row.scheme=="Strang-donor")Check(std::fabs(ew)<=1.25e-3L,"finest donor error");
    }
    // The exact G4 and G4-2 laws truncate above four and three events,
    // respectively. Use the UNCONDITIONAL restricted moment sum(p W+)/W+0.
    // p=log2(|(y4-y8)/(y8-y16)|), without a fit to an assumed limiting value.
    for (const auto& item:ref.trees) {
      const auto& y=item.second;
      const long double p0=std::log2(std::fabs((y[0].first-y[1].first)/(y[1].first-y[2].first)));
      const long double wp=std::log2(std::fabs((y[0].second-y[1].second)/(y[1].second-y[2].second)));
      const bool nominal=item.first.second=="strang";
      for(auto p:{p0,wp})Check(std::isfinite(p)&&((1.97L<=p&&p<=2.01L)==nominal),"exact tree order control");
      orders<<item.first.first<<','<<item.first.second<<','<<p0<<','<<wp<<'\n';
    }
    out.close();orders.close();
    result.metrics={{"S1_rows",double(rows.size()),20,"==","rows"},
                    {"tree_order_checks",double(2*ref.trees.size()),12,"==","orders"},
                    {"maximum_reported_donor_fraction",double(maxCfl),1,"<=","dimensionless"}};
    result.artifacts={raw,errors,trees};
    result.configuration={"S1 plasma seconds; W/Q and stopped probability; G4/G4-2 exact laws",
                          "S1_review=9931397106f9df883298177db1b28052d2c107a74996391917e20deb880afbff"};
    result.status=Status::Pass;result.message="Exact split, production donor stage and both exact-tree controls meet their order criteria.";
  } catch(const std::ios_base::failure& ex) {result.status=Status::Error;result.message=ex.what();}
    catch(const std::exception& ex) {result.status=Status::Fail;result.message=ex.what();}
  return result;
}
}
Descriptor FiniteWave28Descriptor() {
  Descriptor d;d.id="FWE28";d.group="FWE";d.name="Outer-splitting convergence";
  d.description="S1 production collision lattice and one-cell WKB donor stage; compressed exact G4/G4-2 chronology laws.";
  d.initialization=InitializationLevel::None;d.runtime=RuntimeClass::Routine;
  d.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  d.seedCapability=SeedCapability::Deterministic;d.repeatSupported=true;
  d.seedPolicy="deterministic jump law; no random draws";d.stateIsolation="private wave tube, reservoirs and lattice";
  d.tags={"finite-wave-energy","controlled-verification","continuum"};d.callback=Run;return d;
}
}}
