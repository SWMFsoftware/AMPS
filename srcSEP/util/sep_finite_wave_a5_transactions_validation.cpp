// The native registry uses the same scored driver paths as the standalone
// layouts. Each rank repeats the entire experiment to test reproducibility.
#include "sep_finite_wave_a5_transactions_validation.h"
#include "sep_finite_wave_a5_csv_digest.h"
#include "sep_finite_wave_a5_transactions_assets.h"
#include "../test/fwe31_cases.h"
#include <fstream>
#include <iterator>
#include <stdexcept>

namespace SEP { namespace Testing {
namespace {
struct Preparation {
  const char* name;
  int (*run)(std::uint64_t,const std::string&);
  const char* artifact;
};
// Replay checks persisted optical depth τ(t)=τ_anchor−Q(t−t_anchor).
// Transitions compares Rebase's no-op, retry and reactivation paths. X1
// transfers that residual to the destination's rate and intentionally
// rejects the final trial step after a collision. Exact cuts distinguish
// an event due at t_end from one inside the half-open collision interval.
const Preparation Cases[]={
  {"replay",RunFwe31Replay,"FWE31-replay.csv"},
  {"transitions",RunFwe31Transitions,"FWE31-transitions.csv"},
  {"X1",RunFwe31X1,"FWE31-X1.csv"},
  {"exact-cuts",RunFwe31ExactCuts,"FWE31-exact-cuts.csv"}
};

Result Run() {
  Result r;
  r.id="FWE31";
  r.hasSeed=true;
  r.seed=TestSeed(20261129,31);
  const std::string directory=GetExecutionContext().artifactDirectory;
#ifdef SRCSEP_FWE_A5_SOURCE_DIR
  const std::string root=SRCSEP_FWE_A5_SOURCE_DIR;
#else
  const std::string root="srcSEP";
#endif
  try {
    if(directory.empty())throw std::ios_base::failure("missing FWE31 artifact directory");
    // X1 has a frozen independently integrated 256-bit record at the
    // canonical seed; the runtime replay uses its SI inputs at all seeds.
    // A changed asset cannot legitimately count as an engine discrepancy.
    for(const auto& input:FWE31Assets::Files) {
      std::ifstream file(root+"/"+input.name,std::ios::binary);
      if(!file)throw std::ios_base::failure(std::string("missing FWE31 input: ")+input.name);
      const std::string bytes((std::istreambuf_iterator<char>(file)),{});
      if(file.bad() || AMPS::InputDigest::Sha256Hex(bytes)!=input.sha256)
        throw std::ios_base::failure(std::string("stale or unreadable FWE31 input: ")+input.name);
    }
    bool failed=false,error=false;
    std::set<std::string> names;
    for(const auto& item:Cases) {
      std::string status="PASS",reason;
      try {
        const int rc=item.run(r.seed,directory);
        if(rc==1)throw std::runtime_error("a scientific transaction assertion failed");
        if(rc!=0)throw std::invalid_argument("case setup or readback error");
      } catch(const std::ios_base::failure& e){status="ERROR";reason=e.what();}
        catch(const std::logic_error& e){status="ERROR";reason=e.what();}
        catch(const std::runtime_error& e){status="FAIL";reason=e.what();}
        catch(const std::exception& e){status="ERROR";reason=e.what();}
      // Record successful sibling groups even if a noncanonical seed fails
      // X1's preconditions. Rank-local diagnostics remain available on FAIL.
      const std::string path=directory+"/"+item.artifact;
      names.insert(item.artifact);
      std::ifstream file(path,std::ios::binary);
      if(file.peek()!=std::char_traits<char>::eof())r.artifacts.push_back(path);
      else if(status=="PASS"){status="ERROR";reason="missing or empty "+path;}
      if(status=="ERROR")error=true;
      if(status=="FAIL")failed=true;
      r.configuration.push_back(std::string("case_")+item.name+"="+status);
      if(!reason.empty())r.configuration.push_back(std::string("case_detail_")+item.name+"="+reason);
      r.metrics.push_back({std::string("FWE31:")+item.name,status=="PASS"?1.0:0.0,1,"==","preparation"});
    }
    if(error||failed) {
      r.status=error?Status::Error:Status::Fail;
      r.message="See each preparation's transaction evidence and first discrepancy.";
    } else {
      r.configuration.push_back("scientific_csv_sha256="+ScientificCsvDigest(r.artifacts,names,directory));
      r.status=Status::Pass;
      r.message="Replay, Rebase transactions, migration and exact deadline ownership passed.";
    }
  } catch(const std::exception& e){r.status=Status::Error;r.message=e.what();}
  return r;
}
}
Descriptor FiniteWave31Descriptor(){
  Descriptor d;
  d.id="FWE31";d.group="FWE";d.name="Chronology reproducibility, transactions and migration";
  d.description="Verify restart, residual clocks, atomic rollback, two-cell migration and half-open collision cuts.";
  d.initialization=InitializationLevel::None;d.runtime=RuntimeClass::Routine;
  d.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  d.seedCapability=SeedCapability::Context;d.repeatSupported=true;
  d.seedPolicy="TestSeed(20261129,31); canonical X1 reference and independent sequence at each effective seed";
  d.stateIsolation="rank-private cells, per-particle marked clocks and independent X1 references";
  d.tags={"finite-wave-energy","controlled-verification","chronology","restart","migration"};
  d.callback=Run;
  return d;
}
} }
