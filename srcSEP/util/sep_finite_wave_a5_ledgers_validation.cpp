// Linked FWE29: independently score every prescribed ledger geometry with
// the same material, collision, WKB and oracle code as the standalone suite.
#include "sep_finite_wave_a5_ledgers_validation.h"
#include "sep_finite_wave_a5_csv_digest.h"
#include "sep_finite_wave_a5_ledgers_assets.h"

#include <fstream>
#include <iterator>
#include <stdexcept>

int RunFwe29ExpansionCase(bool spatial,const std::string& directory);
int RunFwe29Supply(const std::string& directory);
int RunFwe29P1(const std::string& directory);
int RunFwe29L1X(const std::string& directory);

namespace SEP { namespace Testing {
namespace {
int SpectralExpansion(const std::string& d){return RunFwe29ExpansionCase(false,d);}
int SpatialExpansion(const std::string& d){return RunFwe29ExpansionCase(true,d);}

struct Preparation {
  const char* name;
  int (*run)(const std::string&);
  std::vector<std::string> files;
};
// These ordered preparations exercise different balances: compression,
// pressure work on a moving tube, fixed-reservoir supply, actual spectral
// escape, and bounded many-particle backreaction. Count a preparation as
// passing only after its physical assertions and every expected CSV succeed.
const Preparation Cases[]={
  {"L1-P",SpectralExpansion,{"FWE29-L1-P.csv"}},
  {"L1-PI",SpatialExpansion,{"FWE29-L1-PI.csv"}},
  {"L1-S",RunFwe29Supply,{"FWE29-L1-S.csv","FWE29-L1-S-K12.csv","FWE29-L1-S-identity.csv"}},
  {"L1-X",RunFwe29L1X,{"FWE29-L1-X.csv","FWE29-L1-X-readback.csv"}},
  {"P1",RunFwe29P1,{"FWE29-P1.csv"}}
};

Result Run() {
  Result result;
  result.id="FWE29";
  const auto directory=GetExecutionContext().artifactDirectory;
#ifdef SRCSEP_FWE_A5_SOURCE_DIR
  const std::string root=SRCSEP_FWE_A5_SOURCE_DIR;
#else
  const std::string root="srcSEP";
#endif
  try {
    if(directory.empty())throw std::ios_base::failure("missing FWE29 artifact directory");
    // Pin the actual SI data, pre-score coefficients and their declared
    // source files to this executable. A stale reference is an asset ERROR
    // before any rank scores a physics case.
    for(const auto& input:FWE29Assets::Files) {
      std::ifstream f(root+"/"+input.name,std::ios::binary);
      std::string bytes((std::istreambuf_iterator<char>(f)),{});
      if(!f.is_open()||f.bad()||AMPS::InputDigest::Sha256Hex(bytes)!=input.sha256)
        throw std::ios_base::failure(std::string("missing or stale FWE29 reference: ")+input.name);
    }
    std::set<std::string> expected;
    bool failed=false,error=false;
    for(const auto& entry:Cases) {
      std::string outcome="PASS",reason;
      try {
        const int rc=entry.run(directory);
        if(rc==2)throw std::ios_base::failure("case reported an I/O or reference error");
        if(rc!=0)throw std::runtime_error("one or more scientific assertions failed");
      }
      catch(const std::ios_base::failure& e){outcome="ERROR";reason=e.what();error=true;}
      catch(const std::exception& e){outcome="FAIL";reason=e.what();failed=true;}
      for(const auto& name:entry.files) {
        expected.insert(name);
        const std::string file=directory+"/"+name;
        std::ifstream csv(file,std::ios::binary);
        if(csv.peek()!=std::char_traits<char>::eof())result.artifacts.push_back(file);
        else if(outcome=="PASS"){
          outcome="ERROR";reason="missing or empty "+name;error=true;
        }
      }
      result.configuration.push_back(std::string("case_")+entry.name+"="+outcome);
      if(outcome!="PASS")result.configuration.push_back(std::string("case_detail_")+entry.name+"="+reason);
      result.metrics.push_back({std::string("FWE29:")+entry.name,outcome=="PASS"?1.0:0.0,1,"==","preparation"});
    }
    if(!failed&&!error) {
      result.configuration.push_back("scientific_csv_sha256="+ScientificCsvDigest(result.artifacts,expected,directory));
      result.status=Status::Pass;
      result.message="All five FWE29 preparations pass their frozen wave and particle ledger checks.";
    } else {
      result.status=error?Status::Error:Status::Fail;
      result.message="Read individual case status and retained ledgers for the first failing operand.";
    }
  } catch(const std::ios_base::failure& e){result.status=Status::Error;result.message=e.what();}
  return result;
}
}
Descriptor FiniteWave29Descriptor() {
  Descriptor d;
  d.id="FWE29";d.group="FWE";d.name="Outer energy ledgers with WKB work, boundary supply and spectral escape";
  d.description="Audit compression, cap work and supply, spectral escape and particle backreaction over each accepted material-collision-material step.";
  d.initialization=InitializationLevel::None;d.runtime=RuntimeClass::Routine;
  d.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  d.seedCapability=SeedCapability::Deterministic;
  d.seedPolicy="Prescribed L1 event schedule and frozen 64-particle P1 replay";
  d.stateIsolation="rank-private particle/wave state and independent SI reference tables";
  d.tags={"finite-wave-energy","controlled-verification","chronology","energy-ledger"};
  d.callback=Run;
  return d;
}
} }
